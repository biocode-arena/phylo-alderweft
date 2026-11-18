#pragma once
#include "model.hpp"

// Keep a representative sample and use a reserve on loci carrying data for
// taxa which otherwise have very few observations in a long supermatrix.
inline vector<Pattern> coverage_sample(const Alignment& a,const vector<Pattern>& all,int limit,unsigned seed) {
    auto ordinary=select_patterns(all,limit,seed);
    if((int)all.size()<=limit || limit<192)return ordinary;
    int target=std::min(220,std::max(48,limit/8));
    vector<int> observed(a.n);
    auto count=[&](const vector<Pattern>& s){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<a.n;++i)for(auto pat:s)if(a.seq[i][pat.site]<a.states)observed[i]+=pat.weight;
    };
    count(ordinary);
    if(*std::min_element(observed.begin(),observed.end())>=target)return ordinary;
    auto selected=select_patterns(all,limit*4/5,seed);
    std::fill(observed.begin(),observed.end(),0);count(selected);
    vector<uint8_t> used(a.length);
    int slots=0;
    for(auto s:selected){used[s.site]=1;slots+=s.weight;}
    std::mt19937 rng(seed^0x4311);
    for(int round=0;round<4 && slots<limit;++round){
        vector<double> score(all.size(),0.);
        vector<int> sparse;
        for(int i=0;i<a.n;++i)if(observed[i]<target)sparse.push_back(i);
        for(int i:sparse){
            double need=double(target-observed[i])/std::sqrt(1.+observed[i]);
            const auto& row=a.seq[i];
            for(int j=0;j<(int)all.size();++j)if(row[all[j].site]<a.states)score[j]+=need;
        }
        vector<std::pair<double,int>> rank;rank.reserve(all.size());
        for(int j=0;j<(int)all.size();++j)if(!used[all[j].site]){
            double u=(rng()+.5)/(double(rng.max())+1.);
            rank.emplace_back(-std::log(u)/((1.+score[j])*std::min(5,all[j].weight)),j);
        }
        int take=std::min<int>(rank.size(),(limit-slots+3-round)/(4-round));
        std::partial_sort(rank.begin(),rank.begin()+take,rank.end());
        vector<Pattern> added;
        for(int j=0;j<take;++j){
            int site=all[rank[j].second].site;used[site]=1;added.push_back({site,1});
        }
        count(added);selected.insert(selected.end(),added.begin(),added.end());slots+=take;
    }
    std::sort(selected.begin(),selected.end(),[](auto x,auto y){return x.site<y.site;});
    return selected;
}
