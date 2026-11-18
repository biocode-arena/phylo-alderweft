#pragma once
#include "calibrate.hpp"
#include "duplicates.hpp"
#include "indels.hpp"
#include "rates.hpp"
#include "pairmodel.hpp"
#include "regions.hpp"
#include "spr.hpp"
#include "fusion.hpp"
#include "backbone.hpp"
#include "affinity.hpp"
#include "sampling.hpp"
#include "fullspr.hpp"
#include <unistd.h>

struct Budget {
    double start,limit;
    bool room(double cost) const {return now()-start+1.3*cost+5.<limit;}
};
inline size_t working_memory() {
    size_t capacity=0;
    long pages=sysconf(_SC_PHYS_PAGES),page=sysconf(_SC_PAGESIZE);
    if(pages>0 && page>0)capacity=size_t(pages)*page;
    for(const char* file:{"/sys/fs/cgroup/memory.max","/sys/fs/cgroup/memory/memory.limit_in_bytes"}){
        std::ifstream f(file);uint64_t bytes;if(f>>bytes && bytes>0 && (!capacity || bytes<capacity))capacity=bytes;
    }
    return std::max<size_t>(64000000,std::min<size_t>(1800000000ull,capacity?capacity/4:1500000000ull));
}

template<int K> double smooth(Pruner<K>& p,int rounds) {
    double prev=-1e100;
    for(int i=0;i<rounds;++i){
        double val=branch_sweep(p,i==0?0.8:0.92);
        if(i>0 && val-prev<0.015)return val;
        prev=val;
    }
    return prev;
}
inline vector<uint8_t> near_moves(const Tree& tree,const vector<int>& centers) {
    vector<uint8_t> mask(tree.edges.size());
    vector<int> frontier=centers;
    for(int e:centers)mask[e]=1;
    for(int distance=0;distance<3;++distance){
        vector<int> next;
        for(int e:frontier)for(int u:{tree.edges[e].u,tree.edges[e].v})if(u>=tree.n){
            for(int k:tree.nodes[u].edge)if(!mask[k]){mask[k]=1;next.push_back(k);}
        }
        frontier=std::move(next);
    }
    return mask;
}

template<int K> double nni_climb(Pruner<K>& p,int depth,int full_rounds,const Budget& budget) {
    double val=smooth(p,2),cost=0.;
    for(int stage=0;stage<2;++stage){
        vector<uint8_t> active;
        int limit=stage==0?depth:full_rounds;
        for(int step=0;step<limit && budget.room(cost);++step){
            double tic=now();vector<int> changed;
            int cycles=stage==0?0:(step+1==limit?2:1);
            if(step%4==0)active.clear();
            int count=nni_round(p,cycles,15.,active.empty()?nullptr:&active,&changed);
            if(!count && !active.empty())count=nni_round(p,cycles,15.,nullptr,&changed);
            if(!count && cycles==1 && full_rounds>=5 && budget.room(2*cost))
                count=nni_round(p,2,16.,nullptr,&changed);
            if(!count)break;
            val=branch_sweep(p);cost=now()-tic;
            active=near_moves(p.tree,changed);
        }
    }
    return val;
}

template<int K> void perturb(Pruner<K>& p,std::mt19937& rng,int count) {
    p.fill();auto& t=p.tree;
    vector<double> loss(t.edges.size(),1e15);
    #pragma omp parallel
    {
        vector<Terms<K>> tmp;
        #pragma omp for schedule(dynamic,4)
        for(int e=0;e<(int)t.edges.size();++e)if(t.edges[e].u>=t.n && t.edges[e].v>=t.n){
            p.edge_spectrum(e,tmp);
            loss[e]=std::max(0.,p.template eval<true,false>(tmp,t.edges[e].t).logl-p.template eval<true,false>(tmp,minlen).logl);
        }
    }
    vector<std::pair<double,int>> order;
    for(int e=0;e<(int)t.edges.size();++e)if(loss[e]<1e14){
        double u=(rng()+0.5)/(double(rng.max())+1.);
        order.emplace_back(-std::log(u)*(0.6+std::min(100.,loss[e])),e);
    }
    std::sort(order.begin(),order.end());
    vector<uint8_t> used(t.nodes.size());
    for(auto [value,e]:order){
        Quartet q(t,e,p.slot);
        if(used[q.u] || used[q.v])continue;
        t.interchange(q.u,q.v,q.arm[1],q.arm[2+(rng()&1)]);
        t.edges[e].t=std::min(0.15,std::max(0.003,t.edges[e].t));
        used[q.u]=used[q.v]=1;if(--count<=0)break;
    }
    p.plan();
}

template<int K> double search_basin(Pruner<K>& p,const vector<Pattern>& sites,const Budget& budget,
                                    bool expensive,int seed) {
    int n=p.tree.n;
    int depth=std::max(8,int(std::ceil(std::log2(n)))*2);
    nni_climb(p,depth,depth,budget);
    if(n>=40 && budget.room(2.)){
        int m=std::min(K==4?220:120,std::max(16,int(2.7*std::sqrt(n))));
        bool changed=assemble_backbone(p,m,seed+47,[&](Pruner<K>& b,const Tree& original){
            nni_climb(b,9,5,budget);
            for(int j=0;j<2;++j){
                int jumps=exchange_splits(b,original);
                jumps+=spr_round(b,sites,std::min(14,7+3*j),4,seed+j,24);
                if(!jumps)break;
                nni_climb(b,9,6,budget);
            }
        });
        if(changed)nni_climb(p,depth,depth,budget);
    }
    double cost=0.;int misses=0;
    for(int it=0;it<(expensive?5:3) && budget.room(cost*1.4);++it) {
        double tic=now();
        int radius=it==0?6:std::min(expensive?13:10,8+it);
        int keep=it==0?2:(expensive?5:3);
        int moves=spr_round(p,sites,radius,keep,seed+it*91,22);
        cost=now()-tic;
        if(moves){
            nni_climb(p,depth,depth,budget);misses=0;
        } else if(++misses>=2)break;
    }
    if(budget.room(std::max(1.,2*cost))){
        if(placement_round(p,expensive?2:1,seed+913))nni_climb(p,depth,depth,budget);
    }
    return smooth(p,4);
}

template<int K> vector<Pattern> working_sites(const Alignment& a,const vector<Pattern>& all,const vector<int8_t>& mode,
                                size_t mem,int rates,int seed=581,int cap=0) {
    int n=a.n,limit=std::min<int>(all.size(),cap?cap:(K==4?9000:4800));
    while(true){
        auto data=select_patterns(all,limit,seed);
        size_t need=cache_bytes<K>(n,Layout(data,mode,rates));
        if(need<=mem || limit<=32){
            if(all.size()>data.size()*2)data=coverage_sample(a,all,limit,seed);
            need=cache_bytes<K>(n,Layout(data,mode,rates));
            if(need<=mem || limit<=32)return data;
        }
        limit=std::max(32,int(limit*(0.94*mem/need)));
    }
}

// Column jackknifing temporarily changes the topology objective. Restore all
// columns to test the new basin, and also test its individual sister clades
// against the incumbent full-data tree.
template<int K> double site_restarts(const Alignment& a,Tree& tree,Model<K>& model,
                         const vector<Pattern>& all,const vector<int8_t>& mode,
                         const Budget& budget,double estimate,double best) {
    double cost=std::max(1.,estimate*.6);
    int base_tries=a.n<2400?2:1;
    constexpr double minimum_gain=0.10;
    bool improved=false;
    for(int it=0;it<base_tries+(improved?1:0) && budget.room(cost*1.6);++it){
        double tic=now();
        std::mt19937 rng(381971+it*59513);
        double fraction=it==0?.68:(it==1?.52:.76);
        vector<Pattern> sample;sample.reserve(all.size());
        for(auto s:all){
            int w=std::binomial_distribution<int>(s.weight,fraction)(rng);
            if(w)sample.push_back({s.site,w});
        }
        if(sample.size()<12)break;
        Tree candidate=tree;
        {
            Pruner<K> p(a,candidate,model,sample,mode);
            nni_climb(p,7,3,budget);
            if(spr_round(p,sample,7,2,15917+it,18))nni_climb(p,6,3,budget);
        }
        if(!budget.room(std::max(1.,now()-tic)))break;
        Tree donor=candidate;
        Pruner<K> p(a,candidate,model,all,mode);
        nni_climb(p,10,6,budget);
        if(exchange_splits(p,tree))nni_climb(p,7,4,budget);
        double score=smooth(p,5);
        if(score>best+minimum_gain){tree=candidate;best=score;improved=true;}
        candidate=tree;p.plan();
        if(exchange_splits(p,donor)){
            nni_climb(p,7,5,budget);score=smooth(p,4);
            if(score>best+minimum_gain){tree=candidate;best=score;improved=true;}
        }
        cost=now()-tic;
    }
    return best;
}

template<int K> void infer(Alignment& a,Tree& tree,const std::function<void(const Tree&)>& write,
                           const Budget& budget) {
    Model<K> model(a);
    auto all=patterns(a);
    size_t mem=working_memory();
    calibrate(a,tree,model,all);
    if(tree.n==3){
        Pruner<K> p(a,tree,model,select_patterns(all,2048));smooth(p,6);write(tree);return;
    }
    vector<int8_t> pair_mode,nearest;
    auto mode=classify(a,tree,model,all,0.9999,&pair_mode,&nearest);
    if(a.n<200)mode.clear();
    auto residues=all;
    auto gaps=add_indels(a,tree,model,mode);
    Tree second=rate_start(a,model,residues,pair_mode,gaps);
    all.insert(all.end(),gaps.begin(),gaps.end());
    nearest.resize(a.length,indel_cat);
    bool use_point_rates=a.n>=120 && all.size()>2400 && cache_bytes<K>(a.n,Layout(all,mode,4))>2*mem;
    const auto& search_mode=use_point_rates?nearest:mode;
    auto work=working_sites<K>(a,all,search_mode,mem,model.categories);
    Budget initial=budget;
    if(work.size()*2<all.size())initial.limit=std::min(budget.limit,std::max(now()-budget.start+90.,budget.limit*0.34));
    search_stop=initial.start+initial.limit;
    const bool small=double(a.n)*work.size()*K*K<7e8;
    std::cerr<<"search "<<work.size()<<" of "<<all.size()<<" patterns\n";
    double first_score,second_score;
    {
        Pruner<K> p(a,tree,model,work,search_mode);
        first_score=nni_climb(p,7,2,initial);
    }
    write(tree);
    {
        Pruner<K> p(a,second,model,work,search_mode);
        second_score=nni_climb(p,7,2,initial);
    }
    if(second_score>first_score){std::swap(tree,second);std::swap(first_score,second_score);}
    write(tree);
    double stage=now();
    {
        Pruner<K> p(a,tree,model,work,search_mode);
        exchange_splits(p,second);
        first_score=search_basin(p,work,initial,small,1453);
    }
    double cost=now()-stage;
    write(tree);
    if(small && initial.room(cost*2) && second_score>first_score-std::max(25.,a.n*0.12)){
        Pruner<K> p(a,second,model,work,search_mode);
        exchange_splits(p,tree);
        second_score=search_basin(p,work,initial,false,1753);
        if(second_score>first_score+0.01){tree=second;first_score=second_score;write(tree);}
    }
    search_stop=budget.start+budget.limit;
    std::cerr<<"working log likelihood "<<std::setprecision(12)<<first_score<<"\n";
    if(budget.room(cost*0.3)){
        if constexpr(K==4){
            int cap=std::clamp(int(.65*mem/(size_t(a.n)*2*4*(K+1)*4)),64,1800);
            Pruner<K> fit(a,tree,model,select_patterns(residues,cap,397),{},true);
            fit_parameters<K,true>(fit,12);
            std::cerr<<"full-tree GTR fit, alpha "<<model.alpha<<" exchangeabilities";
            for(double x:model.exchange)std::cerr<<' '<<x;
            std::cerr<<" frequencies";
            for(double x:model.pi)std::cerr<<' '<<x;
            std::cerr<<"\n";
        } else calibrate(a,tree,model,residues,true);
        bool finer=choose_categories(a,tree,model,residues);
        if(a.n>=200 || finer){
            mode=classify(a,tree,model,residues,0.99999,nullptr,&nearest);
            for(auto s:gaps)mode[s.site]=nearest[s.site]=indel_cat;
        }
    }
    Layout full(all,mode,model.categories);
    size_t full_bytes=cache_bytes<K>(a.n,full);
    bool regional=full_bytes>mem;
    double final_pass_cost=0.,refined=-1e100;
    if(!regional && budget.room(cost*0.25)){
        Pruner<K> p(a,tree,model,std::move(full),{},{});
        double best=nni_climb(p,8,7,budget);
        Tree record=tree;std::mt19937 rng(532041);
        int tries=small?4:2,failed=0;
        for(int i=0;i<tries && failed<2 && budget.room(cost);++i){
            tree=record;p.plan();
            if(i>0)perturb(p,rng,std::max(3,a.n/(i%2?22:12)));
            int count=spr_round(p,all,i==0?10:7,small?5:3,14581+i,24);
            double score=count||i>0?nni_climb(p,13,10,budget):smooth(p,3);
            if(score>best+0.005){best=score;record=tree;failed=0;write(tree);}
            else if(i>0)++failed;
        }
        tree=std::move(record);p.plan();best=smooth(p,6);
        refined=best;
        std::cerr<<"refined log likelihood "<<best<<"\n";
    } else if(budget.room(cost*0.5)){
        int limit=std::clamp(int(mem/(3.*full.blocks()*sizeof(Block<K>))),4,std::max(4,a.n-2));
        double elapsed=0.;int quiet=0;
        for(int i=0;i<8 && budget.room(std::max(elapsed,cost*0.3));++i){
            double tic=now();
            Regions parts(tree,limit,703+i*37463);
            size_t boundary=2*parts.cuts.size()*size_t(full.blocks())*sizeof(Block<K>);
            auto [moves,score]=boundary>mem?streamed_round(a,tree,model,full):
                regional_round(a,tree,model,full,limit,703+i*37463,3,i>0,i==1);
            if(!std::isfinite(score))break;
            std::cerr<<"region pass "<<i+1<<" moves "<<moves<<" log likelihood "<<score<<"\n";
            write(tree);elapsed=now()-tic;final_pass_cost=elapsed;
            if(i==1 && budget.room(1.4*elapsed+0.4*cost)){
                auto nomination=working_sites<K>(a,all,nearest,mem,model.categories,39077,K==4?1800:1600);
                int jumps=streamed_grafts(a,tree,model,full,nomination,nearest,7553);
                std::cerr<<"full-data SPR moves "<<jumps<<"\n";if(jumps){write(tree);moves+=jumps;}
            }
            quiet=moves?0:quiet+1;
            if(quiet>=2 && i>=2)break;
        }
    }
    write(tree);
    if(!regional && refined>-1e99 && a.n>=160 && all.size()>=64 && budget.room(cost*.6)){
        double score=site_restarts(a,tree,model,all,mode,budget,cost,refined);
        std::cerr<<"site restart log likelihood "<<score<<"\n";write(tree);
    }
    bool classified=false;
    if(!mode.empty())for(auto s:residues)classified|=mode[s.site]>=0;
    if((regional || classified) && budget.room(std::max(1.,0.6*final_pass_cost))){
        vector<int8_t> exact_modes;
        if(!gaps.empty()){
            exact_modes.assign(a.length,-1);for(auto s:gaps)exact_modes[s.site]=indel_cat;
        }
        Layout exact(all,exact_modes,model.categories);
        double score;
        if(cache_bytes<K>(a.n,exact)<=mem){
            Pruner<K> p(a,tree,model,std::move(exact),{},{});
            smooth(p,2);int changes=nni_round(p,1);
            if(changes)nni_climb(p,4,4,budget);
            score=smooth(p,3);
        } else {
            double tic=now();
            auto polish=streamed_round(a,tree,model,exact);
            score=polish.second;
            if(polish.first>std::max(3,a.n/350) && budget.room(now()-tic)){
                write(tree);score=streamed_round(a,tree,model,exact).second;
            }
        }
        if(std::isfinite(score))std::cerr<<"full mixture log likelihood "<<score<<"\n";
        write(tree);
    }
}
