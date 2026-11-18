#pragma once
#include "base.hpp"

struct DistanceMatrix {
    int n;
    vector<float> d;
    explicit DistanceMatrix(int size):n(size),d(size_t(n)*n) {}
    float& at(int i,int j) {return d[size_t(i)*n+j];}
    const float* row(int i) const {return d.data()+size_t(i)*n;}
};

inline DistanceMatrix bridge_missing(const DistanceMatrix& d,DistanceMatrix* variance=nullptr) {
    int n=d.n;
    vector<vector<int>> near(n);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;++i){
        vector<std::pair<float,int>> rank;
        for(int j=0;j<n;++j)if(i!=j && d.row(i)[j]>=0)rank.emplace_back(d.row(i)[j],j);
        int take=std::min<int>(48,rank.size());
        std::partial_sort(rank.begin(),rank.begin()+take,rank.end());
        for(int k=0;k<take;++k)near[i].push_back(rank[k].second);
    }
    DistanceMatrix filled=d;
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(d.row(i)[j]<0){
        double best=1e15;
        auto use=[&](int k){
            float x=d.row(i)[k],y=d.row(j)[k];if(x>=0 && y>=0)best=std::min(best,double(x+y));
        };
        for(int k:near[i])use(k);
        for(int k:near[j])use(k);
        if(best>1e14)for(int k=0;k<n;k+=std::max(1,n/320))use(k);
        float value=best<1e14?best:7.;
        filled.at(i,j)=filled.at(j,i)=value;
        if(variance)variance->at(i,j)=variance->at(j,i)=std::max(1.f,value);
    }
    return filled;
}

inline DistanceMatrix distances(const Alignment& a) {
    const int n=a.n, bits=a.states==4?2:5;
    // Take a reproducible stratified sample only for unusually large pair matrices.
    const int sites=std::min(a.length,n>3500?6144:65536), words=(sites+63)/64;
    vector<int> pos(sites);
    std::mt19937 gen(877481);
    for(int i=0;i<sites;++i) {
        int lo=int(int64_t(i)*a.length/sites),hi=int(int64_t(i+1)*a.length/sites);
        pos[i]=lo+gen()%(hi-lo);
    }
    int stride=(bits+1)*words;
    vector<uint64_t> packed(size_t(n)*stride);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;++i) {
        auto* p=packed.data()+size_t(i)*stride;
        for(int j=0;j<sites;++j) {
            int c=a.seq[i][pos[j]];
            if(c>=a.states)continue;
            uint64_t bit=uint64_t(1)<<(j&63);int w=j>>6;
            p[w]|=bit;
            for(int k=0;k<bits;++k) if(c&(1<<k))p[(k+1)*words+w]|=bit;
        }
    }
    double sat=1.;
    for(double p:a.freq)sat-=p*p;
    sat=std::max(0.05,sat);
    array<float,8193> curve;
    for(int i=0;i<=8192;++i) {
        double p=i/8192.,z=p/sat;
        // Continue linearly for noisy near-saturated distances.
        double cap=0.83,shape=1.;
        double q=std::min(z,cap);
        curve[i]=sat*(shape*(std::pow(1.-q,-1./shape)-1.)+std::max(0.,z-cap)*std::pow(1.-cap,-1./shape-1.));
    }
    DistanceMatrix m(n);
    int missing=0;
    #pragma omp parallel for schedule(dynamic,8) reduction(+:missing)
    for(int i=0;i<n;++i) {
        const auto* x=packed.data()+size_t(i)*stride;
        for(int j=0;j<i;++j) {
            const auto* y=packed.data()+size_t(j)*stride;
            int valid=0,diff=0;
            for(int w=0;w<words;++w) {
                uint64_t v=x[w]&y[w],b=(x[words+w]^y[words+w])|(x[2*words+w]^y[2*words+w]);
                if(bits==5)b|=(x[3*words+w]^y[3*words+w])|(x[4*words+w]^y[4*words+w])|(x[5*words+w]^y[5*words+w]);
                valid+=__builtin_popcountll(v);diff+=__builtin_popcountll(v&b);
            }
            float value=valid?curve[(diff*8192+valid/2)/valid]:-1;
            if(value<0)++missing;
            m.at(i,j)=m.at(j,i)=value;
        }
    }
    if(missing)return bridge_missing(m);
    return m;
}

inline uint64_t pair_tiebreak(int a,int b) {
    if(a>b)std::swap(a,b);
    uint64_t x=(uint64_t(unsigned(a))<<32)|unsigned(b);
    x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;
    return x^(x>>31);
}

inline Tree join_distances(DistanceMatrix d,DistanceMatrix var) {
    int n=d.n;
    Tree t(n);if(n==1)return t;
    if(n==2){t.link(0,1,d.at(0,1));return t;}
    vector<double> sum(n),vsum(n);
    vector<int> id(n),where(2*n);
    for(int i=0;i<n;++i){
        sum[i]=std::accumulate(d.row(i),d.row(i)+n,0.);
        vsum[i]=std::accumulate(var.row(i),var.row(i)+n,0.);
        id[i]=where[i]=i;
    }
    struct Pair {double q;int i,j;};
    vector<Pair> best(n);
    vector<double> correction(n);
    int m=n,next=n;
    while(m>3) {
        for(int i=0;i<m;++i)correction[i]=sum[i]/(m-2);
        const bool batch=m>1400;
        #pragma omp parallel for if(m>400) schedule(static)
        for(int i=0;i<m;++i) {
            Pair p={1e30,i,-1};
            const float* row=d.row(i);
            for(int j=0;j<(batch?m:i);++j)if(i!=j) {
                double q=row[j]-correction[j];
                if(q<p.q || (batch && q==p.q && p.j>=0 &&
                   pair_tiebreak(id[i],id[j])<pair_tiebreak(id[i],id[p.j]))){p.q=q;p.j=j;}
            }
            p.q-=correction[i];best[i]=p;
        }
        vector<Pair> choices;
        if(batch) {
            for(int i=0;i<m;++i) {
                int j=best[i].j;
                if(j<i && best[j].j==i)choices.push_back(best[i]);
            }
        }
        if(m>2200 && int(choices.size())<m/192){
            vector<uint8_t> used(m);
            for(auto pair:choices)used[pair.i]=used[pair.j]=1;
            vector<int> rows(m);std::iota(rows.begin(),rows.end(),0);
            std::sort(rows.begin(),rows.end(),[&](int x,int y){return best[x].q<best[y].q;});
            for(int i:rows){
                if(used[i])continue;
                int partner=-1;double minimum=1e100;
                for(int j=0;j<m;++j)if(j!=i && !used[j]){
                    double q=d.at(i,j)-correction[j];if(q<minimum){minimum=q;partner=j;}
                }
                if(partner>=0){
                    choices.push_back({minimum-correction[i],i,partner});used[i]=used[partner]=1;
                }
                if(int(choices.size())>=m/192)break;
            }
        }
        if(choices.empty())
            choices.push_back(*std::min_element(best.begin(),best.begin()+m,[](auto x,auto y){return x.q<y.q;}));
        std::sort(choices.begin(),choices.end(),[](auto x,auto y){return x.q<y.q;});
        if(batch && int(choices.size())>m/12) choices.resize(m/12);
        for(auto& p:choices){p.i=id[p.i];p.j=id[p.j];}
        for(auto p:choices) {
            int i=where[p.i],j=where[p.j];if(i>j)std::swap(i,j);
            double dij=d.at(i,j),vij=var.at(i,j);
            double bi=0.5*(dij+(sum[i]-sum[j])/(m-2)),bj=dij-bi;
            t.link(next,id[i],bi);t.link(next,id[j],bj);
            double w=vij<1e-8?0.5:std::clamp(0.5+(vsum[j]-vsum[i])/(2*(m-2)*vij),0.,1.);
            double snew=0.,vnew=0.;
            for(int k=0;k<m;++k) if(k!=i && k!=j) {
                double x=d.at(i,k),y=d.at(j,k),vx=var.at(i,k),vy=var.at(j,k);
                float z=w*(x-bi)+(1-w)*(y-bj);
                float v=std::max(0.,w*vx+(1-w)*vy-w*(1-w)*vij);
                sum[k]+=z-x-y;vsum[k]+=v-vx-vy;
                snew+=z;vnew+=v;d.at(i,k)=d.at(k,i)=z;var.at(i,k)=var.at(k,i)=v;
            }
            id[i]=next;where[next++]=i;sum[i]=snew;vsum[i]=vnew;
            --m;
            if(j!=m){
                for(int k=0;k<m;++k)if(k!=j){d.at(k,j)=d.at(j,k)=d.at(m,k);var.at(k,j)=var.at(j,k)=var.at(m,k);}
                sum[j]=sum[m];vsum[j]=vsum[m];id[j]=id[m];where[id[j]]=j;
            }
        }
    }
    for(int i=0;i<3;++i)t.link(next,id[i],0.5*(d.at(i,(i+1)%3)+d.at(i,(i+2)%3)-d.at((i+1)%3,(i+2)%3)));
    return t;
}

inline Tree starting_tree(const Alignment& a){
    auto d=distances(a);
    DistanceMatrix var=d;
    return join_distances(std::move(d),std::move(var));
}
