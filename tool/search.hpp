#pragma once
#include "prune.hpp"

template<int K> double branch_sweep(Pruner<K>& p,double damping=0.8) {
    p.fill();
    double before=p.root_score();
    int count=p.tree.edges.size();
    vector<double> old(count),proposal(count);
    #pragma omp parallel
    {
        vector<Terms<K>> work;
        #pragma omp for schedule(dynamic,4)
        for(int e=0;e<count;++e){
            old[e]=p.tree.edges[e].t;
            p.edge_spectrum(e,work);
            proposal[e]=p.optimize(work,old[e],false).length;
        }
    }
    for(int trial=0;trial<5;++trial) {
        for(int e=0;e<count;++e)p.tree.edges[e].t=old[e]+damping*(proposal[e]-old[e]);
        p.fill(false);
        double after=p.root_score();
        if(after>=before-1e-5)return after;
        damping*=0.5;
    }
    for(int e=0;e<count;++e)p.tree.edges[e].t=old[e];
    return before;
}

struct Quartet {
    int center,u,v;
    array<int,4> arm,slot,outer;
    Quartet(const Tree& t,int e,const vector<int>& slots):center(e),u(t.edges[e].u),v(t.edges[e].v) {
        int idx=0;
        for(int x:{u,v})for(int a:t.nodes[x].edge)if(a!=e){
            arm[idx]=a;int in=2*a+(t.edges[a].u==x);
            slot[idx]=slots[in];outer[idx]=in;++idx;
        }
    }
};
struct NniMove {
    int e,swap;
    double gain;
    array<double,5> lengths;
};
constexpr int quartet_order[3][4]={{0,1,2,3},{0,2,1,3},{0,3,2,1}};

template<int K> class QuartetFit {
    Pruner<K>& p;
    vector<Block<K>> updated[4],across;
    array<const Block<K>*,4> tips;
    vector<Terms<K>> terms;
    array<Matrix<K>,num_categories> mat;
    void matrix(double t) {
        for(int r:p.layout.active)p.model.transition(t,r,mat[r]);
    }
    double center_terms(const int* order) {
        return p.spectrum(terms,[&](int,int b,Block<K>& x,Block<K>& y){
            product(tips[order[0]][b],tips[order[1]][b],x);
            product(tips[order[2]][b],tips[order[3]][b],y);
        });
    }
    void update_arm(const Quartet& q,int k,double len) {
        matrix(len);
        auto& block=updated[k];block.resize(p.nb);
        const auto& src=p.ends[q.outer[k]];
        for(int g=0;g<p.ng;++g){
            auto& gr=p.layout.groups[g];
            for(int r=0;r<gr.count;++r){
                int b=gr.first+r;
                if(src.tip>=0)p.leaf(src.tip,g,b,&mat[gr.cat+r],block[b]);
                else {
                    Block<K> raw;p.raw(src,g,b,raw);
                    transfer(mat[gr.cat+r],raw,block[b]);
                }
            }
        }
        tips[k]=block.data();
    }
public:
    explicit QuartetFit(Pruner<K>& engine):p(engine) {}
    NniMove fit(const Quartet& q,int variant,int cycles,double center) {
        NniMove out{q.center,variant,0.,{}};
        const int* order=quartet_order[variant];
        for(int k=0;k<4;++k){
            tips[k]=p.ptr(q.slot[k]);
            out.lengths[k]=p.tree.edges[q.arm[k]].t;
        }
        out.lengths[4]=center;
        if(!cycles){
            double offset=center_terms(order);
            auto opt=p.optimize(terms,center,true);out.lengths[4]=opt.length;out.gain=offset+opt.logl;
            return out;
        }
        across.resize(p.nb);
        for(int it=0;it<cycles;++it){
            for(int side=0;side<4;side+=2){
                int f=order[2-side],h=order[3-side];
                matrix(out.lengths[4]);
                for(int b=0;b<p.nb;++b){
                    Block<K> joint;product(tips[f][b],tips[h][b],joint);
                    transfer(mat[p.layout.category[b]],joint,across[b]);
                }
                for(int a=0;a<2;++a){
                    int k=order[side+a],sister=order[side+1-a];
                    p.spectrum(terms,[&](int g,int b,Block<K>& x,Block<K>& y){
                        p.raw(p.ends[q.outer[k]],g,b,x);
                        product(tips[sister][b],across[b],y);
                    });
                    double len=p.optimize(terms,out.lengths[k],false).length;
                    if(std::abs(len-out.lengths[k])>1e-8){update_arm(q,k,len);out.lengths[k]=len;}
                }
            }
            double offset=center_terms(order);
            auto opt=p.optimize(terms,out.lengths[4],it==cycles-1);
            out.lengths[4]=opt.length;out.gain=opt.logl+offset;
        }
        return out;
    }
};

template<int K> int nni_round(Pruner<K>& p,int cycles,double window=12.,
                              const vector<uint8_t>* filter=nullptr,vector<int>* changed=nullptr) {
    auto& t=p.tree;
    p.fill();
    double before=p.root_score();
    double base=unnormalized_score(p,before);
    vector<uint8_t> consider=filter?*filter:vector<uint8_t>(t.edges.size(),1);
    if(p.ng>460 && cycles<2){
        SamplePanel<K> sample(p,480,80713+cycles);
        auto& screen=*sample.engine;screen.fill();double reference=unnormalized_score(screen,screen.root_score());
        #pragma omp parallel
        {
            QuartetFit<K> fit(screen);
            #pragma omp for schedule(dynamic,2)
            for(int e=0;e<(int)t.edges.size();++e)if(consider[e] && t.edges[e].u>=t.n && t.edges[e].v>=t.n){
                Quartet q(t,e,screen.slot);
                double a=fit.fit(q,1,0,.03).gain,b=fit.fit(q,2,0,.03).gain;
                consider[e]=std::max(a,b)>reference-20.;
            }
        }
    }
    vector<NniMove> moves(t.edges.size());
    #pragma omp parallel
    {
        QuartetFit<K> fit(p);
        #pragma omp for schedule(dynamic,1)
        for(int e=0;e<(int)t.edges.size();++e){
            if(!search_time_left())continue;
            if(!consider[e] || t.edges[e].u<t.n || t.edges[e].v<t.n)continue;
            Quartet q(t,e,p.slot);
            array<NniMove,3> res;
            for(int v=1;v<3;++v)res[v]=fit.fit(q,v,0,std::min(0.12,std::max(0.005,t.edges[e].t)));
            double threshold=base-(cycles?window:0.);
            if(std::max(res[1].gain,res[2].gain)<threshold)continue;
            res[0]=fit.fit(q,0,0,t.edges[e].t);
            if(cycles){
                threshold=res[0].gain-window;
                for(int v=0;v<3;++v)if(v==0 || res[v].gain>=threshold)
                    res[v]=fit.fit(q,v,cycles,res[v].lengths[4]);
            }
            int v=res[1].gain>res[2].gain?1:2;
            moves[e]=res[v];moves[e].gain-=res[0].gain;
        }
    }
    std::sort(moves.begin(),moves.end(),[](const auto& a,const auto& b){return a.gain>b.gain;});
    vector<uint8_t> used(t.edges.size());vector<NniMove> chosen;
    for(const auto& m:moves){
        if(m.gain<0.002)break;
        Quartet q(t,m.e,p.slot);
        bool occupied=used[m.e];for(int a:q.arm)occupied|=used[a];
        if(occupied)continue;
        chosen.push_back(m);used[m.e]=1;for(int a:q.arm)used[a]=1;
    }
    if(chosen.empty())return 0;
    Tree saved=t;
    for(int count=chosen.size();count;count/=2) {
        t=saved;
        for(int i=0;i<count;++i){
            auto& m=chosen[i];Quartet q(t,m.e,p.slot);
            t.interchange(q.u,q.v,q.arm[1],q.arm[m.swap+1]);
            t.edges[m.e].t=m.lengths[4];
            for(int k=0;k<4;++k)t.edges[q.arm[k]].t=m.lengths[k];
        }
        p.plan();p.fill(false);
        if(p.root_score()>=before-1e-5){
            if(changed)for(int j=0;j<count;++j)changed->push_back(chosen[j].e);
            return count;
        }
    }
    t=saved;p.plan();return 0;
}
