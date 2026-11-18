#pragma once
#include "affinity.hpp"
#include "regions.hpp"

// Nominate on another site sample, then verify placements and refine their
// three branch lengths on every site, including the ones outside that sample.
template<int K> int streamed_grafts(const Alignment& a,Tree& t,Model<K>& model,const Layout& full,
                                    const vector<Pattern>& sample,const vector<int8_t>& mode,int seed) {
    vector<Regraft> nominees;
    {
        Pruner<K> p(a,t,model,sample,mode);
        p.fill();double base=unnormalized_score(p,p.root_score());
        Fitch<K> f(p,sample,900,seed);
        AttachmentProfiles<K> aff(p,seed+527);
        vector<Regraft> best(2*t.edges.size());
        #pragma omp parallel
        {
            vector<int> seen(t.edges.size(),-1);GraftFit<K> fit(p);
            #pragma omp for schedule(dynamic,1)
            for(int id=0;id<(int)best.size();++id){
                if(!search_time_left())continue;
                auto options=f.shortlist(id,8,2);
                auto extra=aff.candidates(id,seen,1);
                for(auto& x:extra)options.push_back(std::move(x));
                for(auto& m:options){
                    if(m.parsimony>20)continue;
                    m.gain=fit.fit(m,2,base-15.)-base;
                    if(m.gain>std::max(0.015,best[id].gain))best[id]=std::move(m);
                }
            }
        }
        for(auto& m:best)if(m.cut>=0)nominees.push_back(std::move(m));
    }
    if(nominees.empty() || !search_time_left())return 0;
    std::sort(nominees.begin(),nominees.end(),[](auto& x,auto& y){return x.gain>y.gain;});
    if(nominees.size()>480)nominees.resize(480);
    for(auto& m:nominees)m.gain=0.;
    vector<array<Eval,3>> slopes(nominees.size());
    double before=stream_panels(a,t,model,full,true,[&](Pruner<K>& p,int){
        double baseline=p.root_score();
        #pragma omp parallel
        {
            GraftFit<K> fit(p);
            #pragma omp for schedule(dynamic,1)
            for(int j=0;j<(int)nominees.size();++j){
                array<Eval,3> d;
                nominees[j].gain+=fit.fit(nominees[j],0,-1e100,&d)-baseline;
                for(int i=0;i<3;++i){slopes[j][i].d1+=d[i].d1;slopes[j][i].d2+=d[i].d2;}
            }
        }
    });
    if(!std::isfinite(before))return 0;
    vector<Regraft> adjusted;
    for(int j=0;j<(int)nominees.size();++j)if(nominees[j].gain>-18.){
        auto m=nominees[j];m.gain=0.;
        for(int i=0;i<3;++i){
            double x=m.lengths[i],g=slopes[j][i].d1,h=slopes[j][i].d2;
            double step=h<0?-g/h:std::copysign(x+.03,g);
            m.lengths[i]=length_bound(x+.83*std::clamp(step,-x,x+.1));
        }
        adjusted.push_back(std::move(m));
    }
    if(!adjusted.empty() && search_time_left()){
        double checked=stream_panels(a,t,model,full,true,[&](Pruner<K>& p,int){
            double baseline=p.root_score();
            #pragma omp parallel
            {
                GraftFit<K> fit(p);
                #pragma omp for schedule(dynamic,1)
                for(int j=0;j<(int)adjusted.size();++j)adjusted[j].gain+=fit.fit(adjusted[j],0)-baseline;
            }
        });
        if(std::isfinite(checked))nominees.insert(nominees.end(),adjusted.begin(),adjusted.end());
    }
    auto chosen=disjoint_grafts(t,nominees);Tree saved=t;
    for(int count=chosen.size();count;count/=2){
        t=saved;for(int i=0;i<count;++i)apply_graft(t,chosen[i]);
        if(global_score(a,t,model,full)>=before-0.001)return count;
    }
    t=std::move(saved);return 0;
}
