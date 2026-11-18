#pragma once
#include "fusion.hpp"
#include "start.hpp"
#include <queue>

struct Frontier {
    vector<int> arcs,skeleton,global;
    vector<uint8_t> on_skeleton;
    Tree original;
    Frontier(const Tree& t,int target,unsigned seed):on_skeleton(t.edges.size()),original(target) {
        vector<int> parent(t.nodes.size(),-1),order={t.n},leaves(t.nodes.size());
        for(size_t j=0;j<order.size();++j){
            int u=order[j];
            if(u<t.n)continue;
            for(int e:t.nodes[u].edge)if(e!=parent[u]){
                int v=t.other(e,u);parent[v]=e;order.push_back(v);
            }
        }
        vector<int> size(2*t.edges.size());
        for(int j=int(order.size())-1;j>0;--j){
            int u=order[j],e=parent[u];if(u<t.n)leaves[u]=1;
            int id=2*e+(u==t.edges[e].v);
            size[id]=leaves[u];size[id^1]=t.n-leaves[u];
            leaves[t.other(e,u)]+=leaves[u];
        }
        int center=t.n,balance=t.n;
        for(int u=t.n;u<(int)t.nodes.size();++u){
            int biggest=0;
            for(int e:t.nodes[u].edge)biggest=std::max(biggest,size[2*e+(u==t.edges[e].u)]);
            if(biggest<balance){center=u;balance=biggest;}
        }
        std::priority_queue<std::pair<double,int>> queue;
        std::mt19937 rng(seed);
        auto push=[&](int u,int e){
            int id=2*e+(u==t.edges[e].u);
            double priority=size[id]==1?0.:size[id]/std::pow(0.05+std::min(0.7,t.edges[e].t),0.36);
            queue.emplace(priority*(0.85+0.3*rng()/double(rng.max())),id);
        };
        skeleton.push_back(center);
        for(int e:t.nodes[center].edge)push(center,e);
        while((int)queue.size()<target){
            int id=queue.top().second;queue.pop();
            int e=id/2,u=(id%2)?t.edges[e].v:t.edges[e].u;
            skeleton.push_back(u);for(int b:t.nodes[u].edge)if(b!=e)push(u,b);
        }
        while(!queue.empty()){arcs.push_back(queue.top().second);queue.pop();}
        std::sort(arcs.begin(),arcs.end());
        global.resize(2*target-2);
        vector<int> local(t.nodes.size(),-1);
        for(int i=0;i<target;++i){
            int id=arcs[i],e=id/2,u=id%2?t.edges[e].v:t.edges[e].u;
            global[i]=u;local[u]=i;
        }
        for(int i=0;i<(int)skeleton.size();++i){global[target+i]=skeleton[i];local[skeleton[i]]=target+i;}
        for(int u:skeleton)for(int e:t.nodes[u].edge)if(!on_skeleton[e]){
            int v=t.other(e,u);on_skeleton[e]=1;original.link(local[u],local[v],t.edges[e].t);
        }
    }
    Tree expand(const Tree& t,const Tree& replacement) const {
        Tree result(t.n);
        for(int e=0;e<(int)t.edges.size();++e)if(!on_skeleton[e]){
            auto x=t.edges[e];result.link(x.u,x.v,x.t);
        }
        for(auto x:replacement.edges)result.link(global[x.u],global[x.v],x.t);
        return result;
    }
};

template<int K> Tree profile_start(const Pruner<K>& p,const vector<vector<Block<K>>>& raw,unsigned seed) {
    int n=raw.size();
    // Stratify site groups for pairwise profile fitting. Retain rate mixtures
    // within a group and all the sites for the later backbone likelihood.
    int cap=K==4?200:96;
    vector<int> groups;
    std::mt19937 rng(seed);
    int use=std::min(cap,p.ng);
    for(int k=0;k<use;++k){
        int lo=k*p.ng/use,hi=(k+1)*p.ng/use;
        groups.push_back(lo+rng()%(hi-lo));
    }
    Layout short_layout;
    vector<int> orig;
    for(int g:groups){
        Group gr=p.layout.groups[g];int first=gr.first;gr.first=orig.size();
        for(int r=0;r<gr.count;++r){orig.push_back(first+r);short_layout.category.push_back(gr.cat+r);}
        short_layout.groups.push_back(gr);
    }
    short_layout.set_active();
    // The spectral transforms depend only on one clade, so reuse them in all pairs.
    vector<vector<Terms<K>>> rotated(n,vector<Terms<K>>(orig.size()));
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;++i)for(int j=0;j<(int)orig.size();++j){
        const auto& x=raw[i][orig[j]];auto& h=rotated[i][j].h;
        if(short_layout.category[j]==indel_cat){h[1]=x.x[0]-x.x[1];continue;}
        for(int k=1;k<K;++k){
            Floats s=x.x[0]*p.model.basis.p[k][0];
            for(int s0=1;s0<K;++s0)s+=x.x[s0]*p.model.basis.p[k][s0];
            h[k]=s;
        }
    }
    // Only the layout and model are used by the scalar branch optimizer.
    Tree stub(3);stub.link(3,0,.1);stub.link(3,1,.1);stub.link(3,2,.1);
    Pruner<K> evaluator(p.aln,stub,p.model,short_layout,{0,0,0},{},true);
    DistanceMatrix d(n),var(n);
    #pragma omp parallel
    {
        vector<Terms<K>> terms(orig.size());
        #pragma omp for schedule(dynamic,1)
        for(int i=0;i<n;++i)for(int j=0;j<i;++j){
            for(const auto& gr:short_layout.groups){
                Ints scales[max_rates],lowest{};
                for(int r=0;r<gr.count;++r){
                    int b=gr.first+r,k0=orig[b];
                    const auto& x=raw[i][k0];const auto& y=raw[j][k0];auto& h=terms[b].h;
                    scales[r]=x.scale+y.scale;
                    if(!r)lowest=scales[r];else lowest=lowest<scales[r]?lowest:scales[r];
                    if(gr.cat==indel_cat){
                        double f=p.model.gap_frequency;
                        h[0]=float(1-f)*x.x[0]*y.x[0]+float(f)*x.x[1]*y.x[1];
                        h[1]=float(f*(1-f))*rotated[i][b].h[1]*rotated[j][b].h[1];
                        for(int k=2;k<K;++k)h[k]=Floats{};
                    } else {
                        Floats q{};for(int a=0;a<K;++a)q+=float(p.model.pi[a])*x.x[a]*y.x[a];
                        h[0]=q;for(int k=1;k<K;++k)h[k]=rotated[i][b].h[k]*rotated[j][b].h[k];
                    }
                }
                if(gr.count>1)for(int r=0;r<gr.count;++r){
                    Floats f=scale_factor(scales[r]-lowest);
                    for(auto& h:terms[gr.first+r].h)h*=f;
                }
            }
            double t=evaluator.optimize(terms,0.35,false,12).length;
            d.at(i,j)=d.at(j,i)=t;var.at(i,j)=var.at(j,i)=std::max(t,0.001);
        }
    }
    return join_distances(std::move(d),std::move(var));
}

template<int K,class Improve> bool assemble_backbone(Pruner<K>& p,int target,unsigned seed,Improve improve) {
    Tree& t=p.tree;
    if(target<4 || target>=t.n)return false;
    p.fill();double before=p.root_score();
    Frontier front(t,target,seed);
    vector<vector<Block<K>>> raw(target,vector<Block<K>>(p.nb));
    vector<const Block<K>*> external(target);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<target;++i){
        external[i]=raw[i].data();const auto& end=p.ends[front.arcs[i]];
        for(int g=0;g<p.ng;++g)for(int r=0;r<p.layout.groups[g].count;++r){
            int b=p.layout.groups[g].first+r;p.raw(end,g,b,raw[i][b]);
        }
    }
    Tree rebuilt=profile_start(p,raw,seed);
    Pruner<K> b(p.aln,rebuilt,p.model,p.layout,vector<int>(target,-1),external);
    improve(b,front.original);
    b.fill(false);double after=b.root_score();
    if(after>before+0.015){
        t=front.expand(t,rebuilt);p.plan();return true;
    }
    return false;
}
