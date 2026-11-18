#pragma once
#include "base.hpp"
struct Taxa {
    vector<string> names;
    vector<vector<int>> groups;
    explicit Taxa(Alignment& a):names(a.names) {
        std::unordered_multimap<uint64_t,int> seen;
        for(int i=0;i<a.n;++i){
            uint64_t h=1469598103934665603ull;
            for(auto c:a.seq[i])h=(h^c)*1099511628211ull;
            int hit=-1;auto candidates=seen.equal_range(h);
            for(auto it=candidates.first;it!=candidates.second;++it){
                if(a.seq[i]==a.seq[groups[it->second][0]]){hit=it->second;break;}
            }
            if(hit<0){seen.emplace(h,groups.size());groups.push_back({i});}
            else groups[hit].push_back(i);
        }
        if((int)groups.size()==a.n)return;
        vector<vector<uint8_t>> seq;vector<string> labels;
        for(const auto& g:groups){seq.push_back(std::move(a.seq[g.front()]));labels.push_back(a.names[g.front()]);}
        a.seq=std::move(seq);a.names=std::move(labels);a.n=groups.size();
        a.freq.fill(0.);for(int s=0;s<a.states;++s)a.freq[s]=0.5;
        for(const auto& row:a.seq)for(auto c:row)if(c<a.states)a.freq[c]+=1.;
        double sum=std::accumulate(a.freq.begin(),a.freq.end(),0.);for(auto& f:a.freq)f/=sum;
    }
    void write(const Tree& t,const string& path) const {
        int n=names.size();
        if(t.n==n){t.write(path,names);return;}
        Tree full(n);
        int next=n+std::max(0,t.n-2);
        auto join=[&](auto&& self,const vector<int>& ids,int lo,int hi)->int{
            if(hi-lo==1)return ids[lo];
            int root=next++,mid=(lo+hi)/2;
            int left=self(self,ids,lo,mid),right=self(self,ids,mid,hi);
            full.link(root,left,minlen);full.link(root,right,minlen);return root;
        };
        if(t.n==1){
            if(n==2)full.link(0,1,minlen);
            else {
                int root=next++;const auto& g=groups[0];
                int a=n/3,b=(2*n)/3;
                full.link(root,join(join,g,0,a),minlen);
                full.link(root,join(join,g,a,b),minlen);
                full.link(root,join(join,g,b,n),minlen);
            }
        } else {
            vector<int> remap(t.nodes.size());
            for(int i=0;i<t.n;++i)remap[i]=join(join,groups[i],0,groups[i].size());
            for(int i=t.n;i<(int)t.nodes.size();++i)remap[i]=n+i-t.n;
            for(auto e:t.edges)full.link(remap[e.u],remap[e.v],e.t);
        }
        full.write(path,names);
    }
};
