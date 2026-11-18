#pragma once
#include "search.hpp"

struct Regraft {
    int cut=-1,hub=-1,parsimony=0;
    vector<int> path;
    array<double,3> lengths{};
    double gain=0.;
};
inline int third_edge(const Tree& t,int u,int a,int b){
    return t.nodes[u].edge[0]^t.nodes[u].edge[1]^t.nodes[u].edge[2]^a^b;
}

// Fitch sets for every rooted component allow a cut subtree to be screened
// against many target edges. Only the path with the subtree removed changes.
template<int K> class Fitch {
    using Mask=std::conditional_t<K==4,uint8_t,uint32_t>;
    const Pruner<K>& p;
    const Tree& t;
    int sites;
    vector<int> weight;
    vector<Mask> masks;
    const Mask* get(int slot) const {return masks.data()+size_t(slot)*sites;}
    static Mask join(Mask a,Mask b){Mask both=a&b;return both?both:Mask(a|b);}
    int join_score(const Mask* a,const Mask* b,const Mask* target,Mask* out) const {
        int cost=0;
        #pragma omp simd reduction(+:cost)
        for(int j=0;j<sites;++j){
            Mask val=join(a[j],b[j]);out[j]=val;
            cost+=((val&target[j])==0)*weight[j];
        }
        return cost;
    }
public:
    Fitch(const Pruner<K>& pr,const vector<Pattern>& data,int cap,int seed):p(pr),t(pr.tree) {
        auto sampled=select_patterns(data,cap,seed);
        sites=sampled.size();
        for(auto s:sampled)weight.push_back(s.weight);
        vector<int> index(p.aln.length,-1);
        if(!p.profiles.empty())for(int g=0;g<p.ng;++g)for(int l=0;l<W;++l)
            if(p.layout.groups[g].weight[l])index[p.layout.groups[g].pos[l]]=g*W+l;
        masks.resize(size_t(p.steps.size())*sites);
        int stride=std::max(32,((sites+omp_get_max_threads()-1)/omp_get_max_threads()+31)/32*32);
        #pragma omp parallel for schedule(static)
        for(int lo=0;lo<sites;lo+=stride){
            int hi=std::min(sites,lo+stride);
            for(const auto& s:p.steps){
                Mask* dst=masks.data()+size_t(s.slot)*sites;
                if(s.leaf>=0){
                    if(p.rows[s.leaf]>=0)for(int j=lo;j<hi;++j)dst[j]=p.aln.mask[p.aln.seq[p.rows[s.leaf]][sampled[j].site]];
                    else for(int j=lo;j<hi;++j){
                        int loc=index[sampled[j].site];
                        if(loc<0){dst[j]=Mask((1u<<K)-1);continue;}
                        int lane=loc%W;const auto& gr=p.layout.groups[loc/W];
                        const Block<K>* raw=p.profiles[s.leaf]+gr.first;
                        double best=-1e100;int selected=0;
                        int states=gr.cat==indel_cat?2:K;
                        for(int r=0;r<gr.count;++r){
                            double v=0.;for(int k=0;k<states;++k)v+=raw[r].x[k][lane];
                            double logv=std::log(std::max(v,1e-35))-logscale*raw[r].scale[lane];
                            if(logv>best){best=logv;selected=r;}
                        }
                        float largest=0.;for(int k=0;k<states;++k)largest=std::max(largest,float(raw[selected].x[k][lane]));
                        Mask bits=0;for(int k=0;k<states;++k)if(raw[selected].x[k][lane]>=0.35f*largest)bits|=Mask(1u<<k);
                        dst[j]=bits;
                    }
                }
                else {
                    const Mask* a=get(s.a);const Mask* b=get(s.b);
                    for(int j=lo;j<hi;++j)dst[j]=join(a[j],b[j]);
                }
            }
        }
    }
    vector<Regraft> shortlist(int id,int radius,int keep) const {
        int cut=id/2;
        int hub=id%2?t.edges[cut].u:t.edges[cut].v;
        vector<Regraft> found;
        if(hub<t.n)return found;
        const Mask* target=get(p.slot[id]);
        vector<Mask> tmp(size_t(radius+3)*sites);
        array<int,2> side;int ns=0;
        for(int e:t.nodes[hub].edge)if(e!=cut)side[ns++]=e;
        const Mask* first=get(p.slot[p.arc(side[0],hub)^1]);
        const Mask* second=get(p.slot[p.arc(side[1],hub)^1]);
        int original=join_score(first,second,target,tmp.data());
        // Retain a small, ordered list. Prefer closer grafts in parsimony ties.
        vector<int> trail;
        auto add=[&](int cost){
            if((int)found.size()==keep && (cost>found.back().parsimony ||
              (cost==found.back().parsimony && trail.size()>=found.back().path.size())))return;
            Regraft m; m.cut=cut;m.hub=hub;m.path=trail;m.parsimony=cost;
            auto pos=std::lower_bound(found.begin(),found.end(),m,[](const Regraft& a,const Regraft& b){
                return std::make_pair(a.parsimony,a.path.size())<std::make_pair(b.parsimony,b.path.size());
            });
            found.insert(pos,std::move(m));if((int)found.size()>keep)found.pop_back();
        };
        auto walk=[&](auto&& self,int u,int previous,const Mask* upstream,int depth)->void{
            if(u<t.n || depth>radius)return;
            Mask* result=tmp.data()+size_t(depth)*sites;
            for(int e:t.nodes[u].edge)if(e!=previous){
                int sister=third_edge(t,u,previous,e);
                const Mask* other=get(p.slot[p.arc(sister,u)^1]);
                const Mask* distal=get(p.slot[p.arc(e,u)^1]);
                for(int j=0;j<sites;++j)result[j]=join(upstream[j],other[j]);
                int cost=0;
                #pragma omp simd reduction(+:cost)
                for(int j=0;j<sites;++j)cost+=((join(result[j],distal[j])&target[j])==0)*weight[j];
                trail.push_back(e);
                if(depth>=2)add(cost-original);
                if(depth<radius)self(self,t.other(e,u),e,result,depth+1);
                trail.pop_back();
            }
        };
        for(int k=0;k<2;++k){
            trail={side[k]};walk(walk,t.other(side[k],hub),side[k],k==0?second:first,1);
        }
        return found;
    }
};

template<int K> class GraftFit {
    Pruner<K>& p;
    vector<Block<K>> upstream,left,pendant,distal;
    array<vector<Block<K>>,3> trans;
    vector<Terms<K>> terms;
    array<Matrix<K>,num_categories> mat;
    void propagate(int arm,const vector<Block<K>>& raw,double t){
        for(int r:p.layout.active)p.model.transition(t,r,mat[r]);
        for(int b=0;b<p.nb;++b)transfer(mat[p.layout.category[b]],raw[b],trans[arm][b]);
    }
public:
    explicit GraftFit(Pruner<K>& engine):p(engine),upstream(p.nb),left(p.nb),pendant(p.nb),distal(p.nb){
        for(auto& v:trans)v.resize(p.nb);
    }
    double fit(Regraft& move,int rounds,double minimum=-1e100,array<Eval,3>* derivatives=nullptr) {
        const Tree& t=p.tree;
        int u=move.hub,first=move.path.front();
        int back=third_edge(t,u,move.cut,first);
        const auto* original=p.ptr(p.slot[p.arc(back,u)^1]);
        for(int b=0;b<p.nb;++b)
            transfer(p.matrices[first][p.layout.category[b]],original[b],upstream[b]);
        u=t.other(first,u);
        // At the source, suppress the old attachment. Along the path keep the
        // opposite components from the unchanged part of the reference tree.
        for(int j=1;j<(int)move.path.size();++j){
            int e=move.path[j],sister=third_edge(t,u,move.path[j-1],e);
            const auto* other=p.ptr(p.slot[p.arc(sister,u)^1]);
            for(int b=0;b<p.nb;++b)product(upstream[b],other[b],left[b]);
            if(j+1<(int)move.path.size()){
                for(int b=0;b<p.nb;++b)transfer(p.matrices[e][p.layout.category[b]],left[b],upstream[b]);
                u=t.other(e,u);
            }
        }
        int target=move.path.back();
        const auto& cutend=p.ends[p.arc(move.cut,move.hub)^1];
        const auto& farend=p.ends[p.arc(target,u)^1];
        for(int g=0;g<p.ng;++g){
            const auto& gr=p.layout.groups[g];
            for(int r=0;r<gr.count;++r){
                int b=gr.first+r;p.raw(cutend,g,b,pendant[b]);p.raw(farend,g,b,distal[b]);
            }
        }
        array<const vector<Block<K>>*,3> raw={&pendant,&left,&distal};
        array<double,3> len={t.edges[move.cut].t,length_bound(t.edges[target].t/2),length_bound(t.edges[target].t/2)};
        if(!rounds)len=move.lengths;
        for(int i=0;i<3;++i)propagate(i,*raw[i],len[i]);
        if(!rounds){
            if(derivatives)for(int arm=0;arm<3;++arm){
                p.spectrum(terms,[&](int,int b,Block<K>& x,Block<K>& y){
                    x=(*raw[arm])[b];product(trans[(arm+1)%3][b],trans[(arm+2)%3][b],y);
                });
                (*derivatives)[arm]=p.template eval<false,true>(terms,len[arm]);
            }
            return p.score_messages({trans[0].data(),trans[1].data(),trans[2].data()});
        }
        if(minimum>-1e90){
            double off=p.spectrum(terms,[&](int,int b,Block<K>& x,Block<K>& y){
                x=pendant[b];product(trans[1][b],trans[2][b],y);
            });
            auto start=p.optimize(terms,len[0],true);
            if(off+start.logl<minimum)return off+start.logl;
            len[0]=start.length;propagate(0,pendant,len[0]);
        }
        double score=0.;
        for(int it=0;it<rounds;++it){
            for(int arm:{1,2,0}){
                double offset=p.spectrum(terms,[&](int,int b,Block<K>& x,Block<K>& y){
                    x=(*raw[arm])[b];product(trans[(arm+1)%3][b],trans[(arm+2)%3][b],y);
                });
                bool last=arm==0 && it==rounds-1;
                auto opt=p.optimize(terms,len[arm],last);
                len[arm]=opt.length;
                if(last)score=offset+opt.logl;
                else propagate(arm,*raw[arm],len[arm]);
            }
        }
        move.lengths=len;return score;
    }
};

inline void apply_graft(Tree& t,const Regraft& m) {
    int hub=m.hub,first=m.path.front(),target=m.path.back();
    int back=third_edge(t,hub,m.cut,first);
    int child=t.other(first,hub),near=hub;
    for(size_t i=0;i+1<m.path.size();++i)near=t.other(m.path[i],near);
    for(int& e:t.nodes[child].edge)if(e==first){e=back;break;}
    for(int& e:t.nodes[near].edge)if(e==target){e=first;break;}
    for(int& e:t.nodes[hub].edge)if(e==back){e=target;break;}
    t.change_end(back,hub,child);t.change_end(first,child,near);t.change_end(target,near,hub);
    t.edges[back].t=length_bound(t.edges[back].t+t.edges[first].t);
    t.edges[m.cut].t=m.lengths[0];t.edges[first].t=m.lengths[1];t.edges[target].t=m.lengths[2];
}

inline vector<Regraft> disjoint_grafts(const Tree& t,vector<Regraft>& moves) {
    std::sort(moves.begin(),moves.end(),[](auto& a,auto& b){return a.gain>b.gain;});
    vector<uint8_t> used(t.nodes.size());
    vector<Regraft> chosen;
    for(auto& m:moves) {
        if(m.gain<0.01)break;
        int back=third_edge(t,m.hub,m.cut,m.path.front());
        vector<int> nodes={t.other(m.cut,m.hub),t.other(back,m.hub),m.hub};
        int u=m.hub;
        for(int e:m.path){u=t.other(e,u);nodes.push_back(u);}
        bool conflict=false;for(int v:nodes)conflict|=used[v];
        if(!conflict){chosen.push_back(std::move(m));for(int v:nodes)used[v]=1;}
    }
    return chosen;
}

template<int K> int accept_grafts(Pruner<K>& p,vector<Regraft>& moves,double before) {
    Tree& t=p.tree;auto chosen=disjoint_grafts(t,moves);
    if(chosen.empty())return 0;
    Tree saved=t;
    for(int count=chosen.size();count;count/=2){
        t=saved;for(int i=0;i<count;++i)apply_graft(t,chosen[i]);
        p.plan();p.fill(false);if(p.root_score()>=before-1e-5)return count;
    }
    t=saved;p.plan();return 0;
}

template<int K> int spr_round(Pruner<K>& p,const vector<Pattern>& data,int radius,int keep,int seed,
                               int max_pars_loss=16) {
    p.fill();
    double before=p.root_score();
    double baseline=unnormalized_score(p,before),sample_baseline=0.;
    std::unique_ptr<SamplePanel<K>> sample;
    if(p.ng>(K==4?300:170)){
        sample=std::make_unique<SamplePanel<K>>(p,448,seed);
        sample->engine->fill();sample_baseline=unnormalized_score(*sample->engine,sample->engine->root_score());
    }
    Tree& t=p.tree;
    Fitch<K> fitch(p,data,K==4?1800:1200,seed);
    vector<Regraft> moves(2*t.edges.size());
    #pragma omp parallel
    {
        GraftFit<K> fit(p);
        std::unique_ptr<GraftFit<K>> cheap;
        if(sample)cheap=std::make_unique<GraftFit<K>>(*sample->engine);
        #pragma omp for schedule(dynamic,1)
        for(int id=0;id<(int)moves.size();++id){
            if(!search_time_left())continue;
            auto choices=fitch.shortlist(id,radius,keep);
            Regraft best;
            for(auto& move:choices){
                if(move.parsimony>max_pars_loss)break;
                if(cheap && cheap->fit(move,1,sample_baseline-15.)<sample_baseline-9.)continue;
                move.gain=fit.fit(move,2,baseline-18.)-baseline;
                if(move.gain>best.gain)best=std::move(move);
            }
            moves[id]=std::move(best);
        }
    }
    return accept_grafts(p,moves,before);
}
