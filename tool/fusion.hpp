#pragma once
#include "spr.hpp"
#include <set>

inline uint64_t taxon_hash(uint64_t v) {
    v+=0x9e3779b97f4a7c15ull;
    v=(v^(v>>30))*0xbf58476d1ce4e5b9ull;
    v=(v^(v>>27))*0x94d049bb133111ebull;
    return v^(v>>31);
}
struct Components {
    const Tree& t;
    vector<uint64_t> key;
    vector<int> par,depth;
    Components(const Tree& tree):t(tree),key(2*t.edges.size()),par(t.nodes.size(),-1),depth(t.nodes.size()){
        vector<int> order={t.n};
        vector<uint64_t> set(t.nodes.size());
        for(size_t j=0;j<order.size();++j){
            int u=order[j];
            for(int k=0;k<t.nodes[u].degree;++k){
                int e=t.nodes[u].edge[k];if(e==par[u])continue;
                int v=t.other(e,u);depth[v]=depth[u]+1;par[v]=e;order.push_back(v);
            }
        }
        for(int j=int(order.size())-1;j>0;--j){
            int u=order[j],e=par[u];if(u<t.n)set[u]=taxon_hash(u);
            int id=2*e+(u==t.edges[e].v);
            key[id]=set[u];set[t.other(e,u)]^=set[u];
        }
        for(size_t j=1;j<order.size();++j){
            int u=order[j],e=par[u],id=2*e+(u==t.edges[e].v);key[id^1]=set[t.n]^key[id];
        }
    }
    vector<int> path(int a,int b) const {
        vector<int> front,back;
        while(a!=b){
            if(depth[a]>=depth[b]){int e=par[a];front.push_back(e);a=t.other(e,a);}
            else {int e=par[b];back.push_back(e);b=t.other(e,b);}
        }
        front.insert(front.end(),back.rbegin(),back.rend());return front;
    }
};

// If two subtrees occur in both trees, try the attachment which makes them
// sisters in the donor. Hashes only nominate moves; acceptance uses likelihood.
template<int K> int exchange_splits(Pruner<K>& p,const Tree& donor) {
    Tree& t=p.tree;Components cur(t),alt(donor);
    std::unordered_map<uint64_t,int> match;
    for(int id=0;id<(int)cur.key.size();++id)match.emplace(cur.key[id],id);
    std::set<std::pair<int,int>> seen;
    vector<Regraft> moves;
    auto suggest=[&](int a,int b){
        int cut=a/2,target=b/2;
        int hub=a%2?t.edges[cut].u:t.edges[cut].v;
        int near=b%2?t.edges[target].u:t.edges[target].v;
        if(hub==near || hub<t.n || near<t.n || !seen.emplace(a,b).second)return;
        auto path=cur.path(hub,near);
        if(path.empty() || path.front()==cut || path.back()==target || path.size()>90)return;
        path.push_back(target);
        Regraft move;move.cut=cut;move.hub=hub;move.path=std::move(path);moves.push_back(std::move(move));
    };
    for(int u=t.n;u<(int)t.nodes.size();++u){
        array<int,3> common;
        for(int i=0;i<3;++i){
            int e=donor.nodes[u].edge[i],id=2*e+(donor.edges[e].u==u);
            auto v=match.find(alt.key[id]);common[i]=v==match.end()?-1:v->second;
        }
        for(int k=0;k<3;++k)if(common[k]<0){
            int a=common[(k+1)%3],b=common[(k+2)%3];
            if(a>=0 && b>=0){suggest(a,b);suggest(b,a);}
        }
    }
    if(moves.empty())return 0;
    p.fill();double before=p.root_score(),base=before;
    for(const auto& g:p.layout.groups)if(g.cat!=indel_cat)base+=hsum(g.weight)*std::log(double(p.model.categories));
    #pragma omp parallel
    {
        GraftFit<K> fit(p);
        #pragma omp for schedule(dynamic,1)
        for(int j=0;j<(int)moves.size();++j)moves[j].gain=fit.fit(moves[j],3,base-30.)-base;
    }
    return accept_grafts(p,moves,before);
}
