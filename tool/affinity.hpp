#pragma once
#include "backbone.hpp"

struct Navigation {
    const Tree& tree;
    vector<int> parent,depth,enter,leave,child;
    explicit Navigation(const Tree& t):tree(t),parent(t.nodes.size(),-1),depth(t.nodes.size()),
        enter(t.nodes.size()),leave(t.nodes.size()),child(t.edges.size()){
        int tick=0;
        vector<int> events={t.n};
        while(!events.empty()){
            int u=events.back();events.pop_back();
            if(u<0){leave[~u]=tick;continue;}
            enter[u]=tick++;events.push_back(~u);
            for(int i=0;i<t.nodes[u].degree;++i){
                int e=t.nodes[u].edge[i];if(e==parent[u])continue;
                int v=t.other(e,u);child[e]=v;parent[v]=e;depth[v]=depth[u]+1;events.push_back(v);
            }
        }
    }
    bool below(int u,int v) const {return enter[v]>=enter[u] && enter[v]<leave[u];}
    bool accessible(int source,int cut,int dest) const {
        if(cut==dest)return false;
        int c=child[cut];
        bool within=below(c,child[dest]);
        return c==source?!within:within;
    }
    vector<int> path(int u,int target) const {
        int v=child[target];if(!below(v,u))v=tree.other(target,v);
        vector<int> left,right;
        while(u!=v){
            if(depth[u]>=depth[v]){int e=parent[u];left.push_back(e);u=tree.other(e,u);}
            else{int e=parent[v];right.push_back(e);v=tree.other(e,v);}
        }
        left.insert(left.end(),right.rbegin(),right.rend());left.push_back(target);return left;
    }
};

// Expected tip/subtree log evidence at a candidate edge, using its midpoint
// ancestral posterior, cheaply nominates placements outside a local SPR radius.
template<int K> class AttachmentProfiles {
    const Pruner<K>& p;
    const Tree& t;
    Navigation nav;
    vector<int> group,landmarks;
    int width;
    vector<int8_t> evidence,location;
    static int8_t quantize(double x){return int8_t(std::clamp(std::nearbyint(x),-124.,124.));}
public:
    AttachmentProfiles(Pruner<K>& engine,unsigned seed):p(engine),t(engine.tree),nav(t) {
        int blocks=std::min(p.ng,K==4?28:16);
        std::mt19937 rng(seed);
        for(int i=0;i<blocks;++i){
            int lo=i*p.ng/blocks,hi=(i+1)*p.ng/blocks;group.push_back(lo+rng()%(hi-lo));
        }
        width=blocks*W*K;
        evidence.resize(size_t(t.edges.size())*2*width);
        location.resize(size_t(t.edges.size())*width);
        // The binary group has a single independent class and needs no posterior.
        // Mixed molecular sites use the modal whole-tree rate only for nomination.
        int root=t.n;array<const Block<K>*,3> in;
        for(int j=0;j<3;++j)in[j]=p.ptr(p.slot[p.arc(t.nodes[root].edge[j],root)^1]);
        vector<array<int,W>> modal(blocks);
        for(int j=0;j<blocks;++j){
            const auto& gr=p.layout.groups[group[j]];if(gr.count==1)continue;
            array<Floats,max_rates> val;array<Ints,max_rates> scales;
            for(int r=0;r<gr.count;++r)val[r]=p.root_values(gr.first+r,in,scales[r]);
            for(int l=0;l<W;++l){
                double best=-1e100;
                for(int r=0;r<gr.count;++r){
                    double q=std::log(std::max(1e-35f,val[r][l]))-logscale*scales[r][l];
                    if(q>best){best=q;modal[j][l]=r;}
                }
            }
        }
        #pragma omp parallel for schedule(dynamic,3)
        for(int e=0;e<(int)t.edges.size();++e){
            array<Matrix<K>,num_categories> half;
            for(int r:p.layout.active)p.model.transition(.5*t.edges[e].t,r,half[r]);
            for(int j=0;j<blocks;++j){
                int g=group[j];const auto& gr=p.layout.groups[g];
                for(int r=0;r<gr.count;++r){
                    int cat=gr.cat+r,b=gr.first+r;
                    Block<K> a,c,x,y;
                    p.raw(p.ends[2*e],g,b,a);p.raw(p.ends[2*e+1],g,b,c);
                    transfer(half[cat],a,x);transfer(half[cat],c,y);
                    for(int l=0;l<W;++l)if(gr.weight[l] && modal[j][l]==r){
                        int off=(j*W+l)*K,states=gr.cat==indel_cat?2:K;
                        double pi[K],target[K],sum=0.;
                        for(int k=0;k<states;++k){
                            pi[k]=gr.cat==indel_cat?(k==0?1-p.model.gap_frequency:p.model.gap_frequency):p.model.pi[k];
                            target[k]=double(x.x[k][l])*y.x[k][l]*pi[k];sum+=target[k];
                        }
                        for(int k=0;k<states;++k)
                            location[size_t(e)*width+off+k]=quantize(110*(target[k]/std::max(sum,1e-60)-pi[k]));
                        for(int id:{2*e,2*e+1})if(p.slot[id]>=0){
                            const auto& msg=p.ptr(p.slot[id])[b];double norm=0.;
                            for(int k=0;k<states;++k)norm+=pi[k]*msg.x[k][l];
                            double w=std::min(2.5,std::sqrt(double(gr.weight[l])));
                            for(int k=0;k<states;++k){
                                double ratio=msg.x[k][l]/std::max(norm,1e-50);
                                evidence[size_t(id)*width+off+k]=quantize(23*w*std::log(0.16+0.84*ratio));
                            }
                        }
                    }
                }
            }
        }
        int target=std::min(t.n-1,std::clamp(int(1.45*std::sqrt(t.n)),8,96));
        Frontier f(t,target,seed);
        for(int id:f.arcs){
            int e=id/2,u=id%2?t.edges[e].v:t.edges[e].u;
            landmarks.push_back(e);
            for(int j=0;j<4 && u>=t.n;++j){
                int options[2],n=0;for(int z:t.nodes[u].edge)if(z!=e)options[n++]=z;
                e=options[rng()&1];u=t.other(e,u);
            }
            landmarks.push_back(e);
        }
    }
    int score(int id,int e) const {
        const int8_t* a=evidence.data()+size_t(id)*width;
        const int8_t* b=location.data()+size_t(e)*width;
        int sum=0;
        #pragma omp simd reduction(+:sum)
        for(int j=0;j<width;++j)sum+=int(a[j])*int(b[j]);
        return sum;
    }
    vector<Regraft> candidates(int id,vector<int>& visited,int keep) const {
        vector<Regraft> result;int cut=id/2;
        int source=id%2?t.edges[cut].v:t.edges[cut].u,hub=t.other(cut,source);
        if(hub<t.n)return result;
        using Hit=std::pair<int,int>;
        std::priority_queue<Hit> fringe;vector<Hit> remote;
        vector<std::pair<int,Regraft>> best[2];
        auto add=[&](int e,int value){
            if(visited[e]==id || !nav.accessible(source,cut,e))return;
            visited[e]=id;
            if(value==std::numeric_limits<int>::min())value=score(id,e);
            fringe.emplace(value,e);
            auto path=nav.path(hub,e);if(path.size()<3 || path.size()>85)return;
            auto& list=best[path.size()>7];
            if((int)list.size()>=keep && value<=list.back().first)return;
            Regraft move;move.cut=cut;move.hub=hub;move.path=std::move(path);
            auto pos=std::lower_bound(list.begin(),list.end(),value,[](const auto& a,int v){return a.first>v;});
            list.insert(pos,{value,std::move(move)});if((int)list.size()>keep)list.pop_back();
        };
        auto explore=[&](int max_edges){
            for(int i=0;i<max_edges && !fringe.empty();++i){
                int e=fringe.top().second;fringe.pop();
                for(int u:{t.edges[e].u,t.edges[e].v})if(u>=t.n)
                    for(int z:t.nodes[u].edge)if(z!=e)add(z,std::numeric_limits<int>::min());
            }
        };
        for(int e:t.nodes[hub].edge)if(e!=cut)add(e,std::numeric_limits<int>::min());
        explore(30);
        fringe={};
        for(int e:landmarks)if(visited[e]!=id && nav.accessible(source,cut,e))
            remote.emplace_back(score(id,e),e);
        int seeds=std::min<int>(5,remote.size());
        std::partial_sort(remote.begin(),remote.begin()+seeds,remote.end(),std::greater<Hit>());
        for(int j=0;j<seeds;++j)add(remote[j].second,remote[j].first);
        explore(55);
        for(auto& list:best)for(auto& pair:list)result.push_back(std::move(pair.second));
        return result;
    }
};

template<int K> int placement_round(Pruner<K>& p,int keep,unsigned seed) {
    if(p.tree.n<12)return 0;
    p.fill();double before=p.root_score(),baseline=unnormalized_score(p,before);
    AttachmentProfiles<K> profiles(p,seed);
    vector<Regraft> moves(2*p.tree.edges.size());
    std::unique_ptr<SamplePanel<K>> sample;double subbase=0;
    if(p.ng>180){
        sample=std::make_unique<SamplePanel<K>>(p,400,seed+37);sample->engine->fill();
        subbase=unnormalized_score(*sample->engine,sample->engine->root_score());
    }
    #pragma omp parallel
    {
        vector<int> visited(p.tree.edges.size(),-1);
        GraftFit<K> fit(p);std::unique_ptr<GraftFit<K>> approx;
        if(sample)approx=std::make_unique<GraftFit<K>>(*sample->engine);
        #pragma omp for schedule(dynamic,1)
        for(int id=0;id<(int)moves.size();++id){
            if(!search_time_left())continue;
            auto proposals=profiles.candidates(id,visited,keep);
            for(auto& m:proposals){
                if(approx && approx->fit(m,1,subbase-18.)<subbase-9.)continue;
                m.gain=fit.fit(m,2,baseline-20.)-baseline;
                if(m.gain>moves[id].gain)moves[id]=std::move(m);
            }
        }
    }
    return accept_grafts(p,moves,before);
}
