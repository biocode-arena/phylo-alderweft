#pragma once
#include "calibrate.hpp"

// Estimate a common scale and shape for each discretization on the same
// induced tree. Paired site likelihoods decide whether the finer quadrature
// has enough support to warrant its larger search state.
template<int K> bool choose_categories(const Alignment& a,Tree& t,Model<K>& model,const vector<Pattern>& sites) {
    auto chosen=select_patterns(sites,K==4?900:640,461);
    auto [b,sub]=calibration_sample(a,t,chosen,K==4?420:260);
    vector<Pattern> cols;for(int i=0;i<(int)chosen.size();++i)cols.push_back({i,chosen[i].weight});
    struct Fit{double logl=0,alpha=1,scale=1;vector<double> sites;};
    auto fit=[&](int rates){
        Model<K> m=model;m.categories=rates;m.rate=gamma_rates(m.alpha,rates);
        Pruner<K> p(b,sub,m,cols,{},true);
        Fit best;best.alpha=m.alpha;best.sites.resize(cols.size());
        auto value=[&](double alpha,double scale){
            m.alpha=alpha;m.rate=gamma_rates(alpha,rates);p.fill(false,scale);
            return p.root_score();
        };
        best.logl=value(best.alpha,1.);
        for(double step:{0.23,0.105,0.05})for(int coord=0;coord<2;++coord){
            double alpha=best.alpha,scale=best.scale;
            for(int sign:{-1,1}){
                double x=std::clamp(alpha*std::exp(coord==0?sign*step:0.),0.08,20.);
                double y=std::clamp(scale*std::exp(coord==1?sign*step:0.),0.45,2.2);
                double ll=value(x,y);if(ll>best.logl){best.logl=ll;best.alpha=x;best.scale=y;}
            }
        }
        value(best.alpha,best.scale);best.logl=p.root_score(nullptr,&best.sites);
        return best;
    };
    Fit four=fit(4),eight=fit(8);
    double v=0.,sumw=0.;
    for(int i=0;i<(int)cols.size();++i){
        double diff=eight.sites[i]-four.sites[i];v+=cols[i].weight*diff*diff;sumw+=cols[i].weight;
    }
    double gain=eight.logl-four.logl;
    double noise=std::sqrt(std::max(0.,v-gain*gain/sumw));
    if(gain<=std::max(8.,2.5*noise))return false;
    model.categories=8;model.alpha=eight.alpha;model.rate=gamma_rates(model.alpha,8);
    double factor=eight.scale/four.scale;
    for(auto& e:t.edges)e.t=length_bound(e.t*factor);
    std::cerr<<"eight gamma categories, paired gain "<<gain<<" across "<<sumw<<" sites\n";
    return true;
}
