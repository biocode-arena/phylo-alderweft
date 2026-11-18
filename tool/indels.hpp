#pragma once
#include "calibrate.hpp"

struct GapMarker {
    int lo,hi;
    int present=0,absent=0;
    vector<uint8_t> call;
};

// Score an alignment of binary markers on the residue starting tree. The
// row-permuted comparison keeps the frequency and missingness of each marker.
inline int gap_steps(const Tree& t,const vector<GapMarker>& gaps,const vector<int>& rows) {
    vector<int> order={t.n},parent(t.nodes.size(),-1);
    for(size_t i=0;i<order.size();++i){
        int u=order[i];if(u<t.n)continue;
        for(int e:t.nodes[u].edge)if(e!=parent[u]){int v=t.other(e,u);parent[v]=e;order.push_back(v);}
    }
    int total=0;
    #pragma omp parallel reduction(+:total)
    {
        vector<uint8_t> mask(t.nodes.size());
        #pragma omp for schedule(static)
        for(int j=0;j<(int)gaps.size();++j){
            const auto& call=gaps[j].call;int steps=0;
            for(int k=int(order.size())-1;k>=0;--k){
                int u=order[k];
                if(u<t.n){int c=call[rows[u]];mask[u]=c<2?1<<c:3;}
                else {
                    int v=3;
                    for(int e:t.nodes[u].edge)if(e!=parent[u]){
                        int other=mask[t.other(e,u)],both=v&other;
                        if(!both)++steps;
                        v=both?both:v|other;
                    }
                    mask[u]=v;
                }
            }
            total+=steps;
        }
    }
    return total;
}

inline vector<GapMarker> gap_markers(const Alignment& a,const Tree& tree) {
    const int maxlength=std::min(a.states==4?25:16,std::max(3,a.length/12));
    vector<int> counts(size_t(a.length)*maxlength);
    for(const auto& row:a.seq){
        int i=0;
        while(i<a.length){
            if(row[i]!=254){++i;continue;}
            int start=i;
            while(i<a.length && row[i]==254)++i;
            if(i-start<=maxlength && start>0 && i<a.length && row[start-1]<a.states && row[i]<a.states)
                ++counts[size_t(start)*maxlength+i-start-1];
        }
    }
    vector<std::pair<double,int>> order;
    for(int pos=0;pos<(int)counts.size();++pos)if(counts[pos]>=2 && counts[pos]<=a.n-2){
        int len=1+pos%maxlength;
        double sample=std::min(a.n-counts[pos],counts[pos]);
        order.emplace_back(-std::log1p(sample)/(1.+0.035*len),pos);
    }
    std::sort(order.begin(),order.end());
    vector<uint8_t> used(a.length);
    vector<GapMarker> markers;
    for(auto [priority,ix]:order){
        int lo=ix/maxlength,hi=lo+1+ix%maxlength;
        if(std::any_of(used.begin()+lo,used.begin()+hi,[](auto x){return x!=0;}))continue;
        GapMarker m{lo,hi,0,0,vector<uint8_t>(a.n,255)};
        for(int i=0;i<a.n;++i){
            const auto& row=a.seq[i];
            if(row[lo-1]>=a.states || row[hi]>=a.states)continue;
            bool gap=true,residue=true;
            for(int s=lo;s<hi;++s){gap&=row[s]==254;residue&=row[s]<a.states;}
            if(gap){m.call[i]=1;++m.present;}
            else if(residue){m.call[i]=0;++m.absent;}
        }
        if(m.absent<2 || m.present+m.absent<std::max(8,a.n/8))continue;
        std::fill(used.begin()+lo,used.begin()+hi,1);
        markers.push_back(std::move(m));
        if(markers.size()>=3000)break;
    }
    if(markers.size()<6)return {};
    vector<int> rows(a.n);std::iota(rows.begin(),rows.end(),0);
    double observed=gap_steps(tree,markers,rows),sum=0.,sumsq=0.;
    std::mt19937 rng(482019);
    for(int j=0;j<4;++j){
        std::shuffle(rows.begin(),rows.end(),rng);double val=gap_steps(tree,markers,rows);
        sum+=val;sumsq+=val*val;
    }
    double mean=sum/4.,sd=std::sqrt(std::max(0.,sumsq/4.-mean*mean));
    if(mean-observed<std::max({6.,3.5*sd,0.12*(mean-markers.size())}))return {};
    std::sort(markers.begin(),markers.end(),[](auto& x,auto& y){return x.lo<y.lo;});
    return markers;
}

template<int K> vector<Pattern> add_indels(Alignment& a,Tree& t,Model<K>& m,vector<int8_t>& mode) {
    auto markers=gap_markers(a,t);if(markers.empty())return {};
    if(mode.empty())mode.assign(a.length,-1);
    vector<Pattern> binary;
    double gains=0,absences=0;
    for(const auto& gap:markers){
        for(int i=0;i<a.n;++i)a.seq[i].push_back(gap.call[i]);
        mode.push_back(indel_cat);binary.push_back({a.length++,1});
        gains+=gap.present;absences+=gap.absent;
    }
    m.gap_frequency=std::clamp(gains/(gains+absences),0.005,0.995);
    // Fit the event scale in units of the molecular branch lengths.
    auto training=select_patterns(binary,std::max(24,std::min(384,int(80000000ull/(size_t(a.n)*2*(K+1)*4)))),115);
    Pruner<K> p(a,t,m,training,mode,true);
    double best=-1e100,scale=0.3;
    for(double rate:{0.025,0.07,0.18,0.42,0.9,1.8,3.6,7.2}){
        m.gap_decay=rate;p.fill(false);double ll=p.root_score();
        if(ll>best){best=ll;scale=rate;}
    }
    m.gap_decay=scale;
    std::cerr<<"indel markers "<<binary.size()<<" frequency "<<m.gap_frequency<<" decay "<<scale<<"\n";
    return binary;
}
