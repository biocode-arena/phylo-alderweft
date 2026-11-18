#pragma once
#include "spr.hpp"

struct Regions {
    vector<vector<int>> internals;
    vector<int> owner;
    vector<int> cuts;
    Regions(const Tree& t,int limit,unsigned seed):owner(t.nodes.size(),-1) {
        std::mt19937 rng(seed);
        vector<int> remaining(t.n-2);std::iota(remaining.begin(),remaining.end(),t.n);
        vector<int> tag(t.nodes.size(),0),parent(t.nodes.size()),size(t.nodes.size());
        int serial=0;
        auto split=[&](auto&& self,vector<int> part)->void {
            if((int)part.size()<=limit){
                for(int u:part)owner[u]=internals.size();
                internals.push_back(std::move(part));return;
            }
            ++serial;int label=serial;
            for(int u:part)tag[u]=label;
            vector<int> order={part[rng()%part.size()]};
            parent[order[0]]=-1;
            for(size_t j=0;j<order.size();++j){
                int u=order[j];size[u]=1;
                for(int e:t.nodes[u].edge){
                    int v=t.other(e,u);if(v!=parent[u] && tag[v]==label){parent[v]=u;order.push_back(v);}
                }
            }
            int boundary=-1;double best=1e100;
            double fraction=0.32+0.16*(rng()/double(rng.max()));
            for(int j=int(order.size())-1;j>0;--j){
                int u=order[j];size[parent[u]]+=size[u];
                double loss=std::abs(std::min(size[u],int(part.size())-size[u])-fraction*part.size());
                if(loss<best){best=loss;boundary=u;}
            }
            vector<int> left,right;
            for(int u:order){
                if(u==boundary || (parent[u]>=0 && tag[parent[u]]==-label)){tag[u]=-label;left.push_back(u);}
                else right.push_back(u);
            }
            self(self,std::move(left));self(self,std::move(right));
        };
        split(split,std::move(remaining));
        for(int e=0;e<(int)t.edges.size();++e){
            auto [u,v,len]=t.edges[e];if(u>=t.n && v>=t.n && owner[u]!=owner[v])cuts.push_back(e);
        }
    }
};

struct LocalRegion {
    Tree tree;
    vector<int> globals,rows,boundary,edges;
    LocalRegion(const Tree& full,const Regions& reg,int r):tree(reg.internals[r].size()+2),
        globals(tree.nodes.size(),-1),rows(tree.n,-1),boundary(tree.n,-1) {
        std::unordered_map<int,int> local;
        int idx=tree.n;
        for(int u:reg.internals[r]){globals[idx]=u;local[u]=idx++;}
        int leaf=0;
        for(int u:reg.internals[r]){
            for(int e:full.nodes[u].edge){
                int v=full.other(e,u),j;
                if(v>=full.n && reg.owner[v]==r){
                    if(u>v)continue;
                    j=local[v];
                } else {
                    j=leaf++;globals[j]=v;
                    if(v<full.n)rows[j]=v;
                    else boundary[j]=2*e+(v==full.edges[e].v);
                }
                tree.link(local[u],j,full.edges[e].t);edges.push_back(e);
            }
        }
        if(leaf!=tree.n)throw std::runtime_error("partition boundary mismatch");
    }
    void merge(const Tree& reference,Tree& out,const Regions& reg,int r,vector<double>& sum,
               vector<int>& count) const {
        for(int k=0;k<(int)edges.size();++k){
            int e=edges[k];auto ed=tree.edges[k];int u=globals[ed.u],v=globals[ed.v];
            bool crossing=ed.u<tree.n && boundary[ed.u]>=0;
            crossing|=ed.v<tree.n && boundary[ed.v]>=0;
            if(crossing){
                int local=ed.u>=tree.n?u:v;
                if(reg.owner[reference.edges[e].u]==r)out.edges[e].u=local;
                else out.edges[e].v=local;
            } else {out.edges[e].u=u;out.edges[e].v=v;}
            sum[e]+=ed.t;++count[e];
        }
    }
};

template<int K> size_t cache_bytes(int n,const Layout& layout) {
    return size_t(3*(n-2))*layout.blocks()*sizeof(Block<K>)+size_t(n)*layout.groups.size()*W;
}
template<int K,class Func> double stream_panels(const Alignment& a,Tree& t,Model<K>& model,
                                                 const Layout& layout,bool both,Func visit) {
    // Use moderate panels so the whole alignment never needs a global
    // bidirectional likelihood cache.
    int g0=0;double total=0.;
    size_t bytes=(both?3:2)*size_t(t.n)*sizeof(Block<K>);
    int step=std::max(4,int(270000000ull/bytes));
    typename Pruner<K>::MatrixBank bank;
    while(g0<(int)layout.groups.size()){
        if(!search_time_left())return std::numeric_limits<double>::quiet_NaN();
        int end=g0+1,begin=layout.groups[g0].first;
        while(end<(int)layout.groups.size() && layout.groups[end].first-begin<step)++end;
        Pruner<K> p(a,t,model,layout.slice(g0,end),{},{},!both);
        bank.swap(p.matrices);
        if(p.matrices.empty())p.prepare_matrices(1.,&layout.active);
        p.fill(both,1.,false);total+=p.root_score();visit(p,begin);
        bank.swap(p.matrices);
        g0=end;
    }
    return total;
}
template<int K> double global_score(const Alignment& a,Tree& t,Model<K>& model,const Layout& layout) {
    return stream_panels(a,t,model,layout,false,[](auto&,int){});
}

template<int K> std::pair<int,double> regional_round(const Alignment& a,Tree& full,Model<K>& model,
                         const Layout& layout,int limit,int seed,int local_rounds,bool thorough,bool regraft=false) {
    Regions regions(full,limit,seed);
    vector<vector<Block<K>>> boundary(2*full.edges.size());
    for(int e:regions.cuts)for(int id:{2*e,2*e+1})boundary[id].resize(layout.blocks());
    double before=stream_panels(a,full,model,layout,true,[&](Pruner<K>& p,int first){
        #pragma omp parallel for schedule(static)
        for(int j=0;j<(int)regions.cuts.size();++j)for(int id:{2*regions.cuts[j],2*regions.cuts[j]+1}){
            auto& dst=boundary[id];
            for(int g=0;g<p.ng;++g){
                auto& gr=p.layout.groups[g];
                for(int r=0;r<gr.count;++r){int b=gr.first+r;p.raw(p.ends[id],g,b,dst[first+b]);}
            }
        }
    });
    if(!std::isfinite(before))return {0,before};
    vector<LocalRegion> proposals;
    vector<int> edits(regions.internals.size());
    vector<std::pair<double,int>> gains;
    vector<Pattern> search_data;
    if(regraft)for(auto& g:layout.groups)for(int l=0;l<W;++l)if(g.weight[l])
        search_data.push_back({g.pos[l],int(g.weight[l])});
    for(int r=0;r<(int)regions.internals.size();++r){
        proposals.emplace_back(full,regions,r);
        auto& local=proposals.back();
        if(!search_time_left()){gains.emplace_back(0.,r);continue;}
        vector<const Block<K>*> profiles(local.tree.n,nullptr);
        for(int i=0;i<local.tree.n;++i)if(local.boundary[i]>=0)profiles[i]=boundary[local.boundary[i]].data();
        Pruner<K> p(a,local.tree,model,layout,local.rows,profiles);
        double value=branch_sweep(p);
        for(int j=0;j<local_rounds && search_time_left();++j){
            int accepted=nni_round(p,thorough||j>0?1:0);
            edits[r]+=accepted;
            value=branch_sweep(p);
            if(!accepted)break;
        }
        if(regraft && local.tree.n>=8 && search_time_left()){
            int jumps=spr_round(p,search_data,6,2,seed+r,18);edits[r]+=jumps;
            if(jumps){branch_sweep(p);edits[r]+=nni_round(p,1);value=branch_sweep(p);}
        }
        gains.emplace_back(value-before,r);
    }
    // Whole-tree acceptance accounts for interactions across the cut edges.
    // If the combined proposal loses likelihood, retain progressively smaller
    // batches of the regions with the largest conditional gains.
    std::sort(gains.begin(),gains.end(),std::greater<std::pair<double,int>>());
    for(int count=proposals.size();count && search_time_left();count/=2){
        Tree candidate=full;vector<double> len(full.edges.size());vector<int> seen(full.edges.size());
        int moves=0;
        for(int j=0;j<(int)proposals.size();++j){
            int r=gains[j].second;
            if(j<count){proposals[r].merge(full,candidate,regions,r,len,seen);moves+=edits[r];}
            else {LocalRegion original(full,regions,r);original.merge(full,candidate,regions,r,len,seen);}
        }
        for(auto& node:candidate.nodes)node.degree=0;
        for(int e=0;e<(int)candidate.edges.size();++e){
            auto& ed=candidate.edges[e];ed.t=len[e]/seen[e];
            candidate.nodes[ed.u].edge[candidate.nodes[ed.u].degree++]=e;
            candidate.nodes[ed.v].edge[candidate.nodes[ed.v].degree++]=e;
        }
        double after=global_score(a,candidate,model,layout);
        if(after>=before-0.001){full=std::move(candidate);return {moves,after};}
    }
    return {0,before};
}

// When even the regional boundary profiles exceed the cache budget, reduce
// edge derivatives and NNI likelihoods over site panels.
template<int K> std::pair<int,double> streamed_round(const Alignment& a,Tree& tree,Model<K>& model,const Layout& l){
    constexpr int trials=6;
    struct Candidate {
        double grad=0,hessian=0;
        array<array<double,trials>,2> alt{};
    };
    vector<Candidate> scores(tree.edges.size());
    auto lengths=[](double t){return array<double,trials>{0.0025,0.014,0.055,0.19,0.72,std::max(0.001,t)};};
    double before=stream_panels(a,tree,model,l,true,[&](Pruner<K>& p,int){
        double base=p.root_score();
        for(auto& g:p.layout.groups)if(g.cat!=indel_cat)base+=hsum(g.weight)*std::log(double(p.model.categories));
        #pragma omp parallel
        {
            vector<Terms<K>> terms;
            #pragma omp for schedule(dynamic,2)
            for(int e=0;e<(int)tree.edges.size();++e){
                auto& result=scores[e];auto edge=tree.edges[e];
                p.edge_spectrum(e,terms);auto deriv=p.template eval<false,true>(terms,edge.t);
                result.grad+=deriv.d1;result.hessian+=deriv.d2;
                if(edge.u<tree.n || edge.v<tree.n)continue;
                Quartet q(tree,e,p.slot);auto grid=lengths(edge.t);
                for(int k=1;k<3;++k){
                    const int* order=quartet_order[k];
                    double off=p.spectrum(terms,[&](int,int b,Block<K>& x,Block<K>& y){
                        product(p.ptr(q.slot[order[0]])[b],p.ptr(q.slot[order[1]])[b],x);
                        product(p.ptr(q.slot[order[2]])[b],p.ptr(q.slot[order[3]])[b],y);
                    });
                    for(int j=0;j<trials;++j)result.alt[k-1][j]+=off+p.template eval<true,false>(terms,grid[j]).logl-base;
                }
            }
        }
    });
    if(!std::isfinite(before))return {0,before};
    struct Swap{int e,k;double gain,len;};
    vector<Swap> moves;
    for(int e=0;e<(int)scores.size();++e)if(tree.edges[e].u>=tree.n && tree.edges[e].v>=tree.n){
        auto grid=lengths(tree.edges[e].t);Swap best{e,0,0.005,0.};
        for(int k=0;k<2;++k)for(int j=0;j<trials;++j)if(scores[e].alt[k][j]>best.gain)
            best={e,k+1,scores[e].alt[k][j],grid[j]};
        if(best.k)moves.push_back(best);
    }
    std::sort(moves.begin(),moves.end(),[](auto x,auto y){return x.gain>y.gain;});
    Tree candidate=tree;vector<uint8_t> used(scores.size());
    vector<int> dummy(2*scores.size());int accepted=0;
    for(auto m:moves){
        Quartet q(candidate,m.e,dummy);bool clash=used[m.e];
        for(int x:q.arm)clash|=used[x];
        if(clash)continue;
        candidate.interchange(q.u,q.v,q.arm[1],q.arm[m.k+1]);candidate.edges[m.e].t=m.len;
        used[m.e]=1;for(int x:q.arm)used[x]=1;++accepted;
    }
    for(int it=0;it<4;++it){
        for(int e=0;e<(int)scores.size();++e)if(!used[e]){
            double g=scores[e].grad,h=scores[e].hessian,t=tree.edges[e].t;
            double step=h<0?-g/h:std::copysign(t+0.05,g);
            step=std::clamp(step,-t,t+0.08);
            candidate.edges[e].t=length_bound(t+step*std::ldexp(.8,-it));
        }
        double after=global_score(a,candidate,model,l);
        if(after>=before-0.001){tree=std::move(candidate);return {accepted,after};}
        if(it==1 && accepted){candidate=tree;std::fill(used.begin(),used.end(),0);accepted=0;}
    }
    return {0,before};
}
