#pragma once
#include "base.hpp"
#include "lg.hpp"

// Regularized lower incomplete gamma. Switch tails to avoid slow convergence.
inline double gamma_p(double a,double x) {
    if(x<=0)return 0;
    double factor=std::exp(a*std::log(x)-x-std::lgamma(a));
    if(x<a+1) {
        double term=1/a,sum=term;
        for(int j=1;j<500;++j){term*=x/(a+j);sum+=term;if(term<1e-15*sum)break;}
        return std::clamp(factor*sum,0.,1.);
    }
    double b=x+1-a,c=1e100,d=1/b,h=d;
    for(int j=1;j<500;++j) {
        double an=j*(a-j);
        b+=2;d=b+an*d;if(std::abs(d)<1e-100)d=1e-100;
        c=b+an/c;if(std::abs(c)<1e-100)c=1e-100;
        d=1/d;double delta=c*d;h*=delta;
        if(std::abs(delta-1)<1e-14)break;
    }
    return std::clamp(1-factor*h,0.,1.);
}
constexpr int max_rates=8,indel_cat=max_rates,num_categories=max_rates+1;
using Posterior=array<double,max_rates>;
inline array<double,max_rates> gamma_rates(double a,int categories) {
    array<double,max_rates> out{};
    double prev=0;
    for(int j=0;j<categories-1;++j) {
        double lo=0.,hi=std::max(40.,a+20*std::sqrt(a));
        for(int it=0;it<100;++it) {
            double mid=(lo+hi)/2;
            if(gamma_p(a,mid)<(j+1)/double(categories))lo=mid;else hi=mid;
        }
        double q=gamma_p(a+1,(lo+hi)/2);
        out[j]=categories*(q-prev);prev=q;
    }
    out[categories-1]=categories*(1.-prev);
    return out;
}

template<int K> struct Matrix {float p[K][K];bool binary=false;};

template<int K> struct Model {
    array<double,K> pi{},lambda{};
    array<double,K*(K-1)/2> exchange{};
    double left[K][K]{},right[K][K]{};
    Matrix<K> basis{};
    array<double,max_rates> rate{};
    int categories=4;
    double alpha=0.8;
    double gap_frequency=0.1,gap_decay=0.4;

    explicit Model(const Alignment& a) {
        if constexpr(K==4) {
            for(int i=0;i<K;++i)pi[i]=a.freq[i];
            exchange={1,2,1,1,2,1}; // AC AG CG AT CT GT in lower-triangle order
        } else {
            double total=0;
            for(int i=0;i<K;++i){pi[i]=lg_freq[i];total+=pi[i];}
            for(auto& p:pi)p/=total;
            std::copy(lg_exchange,lg_exchange+190,exchange.begin());
        }
        update();
    }
    void update() {
        rate=gamma_rates(alpha,categories);
        double a[K][K]{},u[K][K]{};
        int idx=0;
        for(int i=0;i<K;++i)for(int j=0;j<i;++j){
            double s=exchange[idx++];
            a[i][i]-=s*pi[j];a[j][j]-=s*pi[i];
            a[i][j]=a[j][i]=s*std::sqrt(pi[i]*pi[j]);
        }
        double mean=0.;for(int i=0;i<K;++i)mean-=pi[i]*a[i][i];
        for(int i=0;i<K;++i){u[i][i]=1.;for(int j=0;j<K;++j)a[i][j]/=mean;}
        for(int sweep=0;sweep<70;++sweep) {
            double largest=0;
            for(int i=0;i<K;++i)for(int j=i+1;j<K;++j){
                double x=a[i][j];largest=std::max(largest,std::abs(x));
                if(std::abs(x)<1e-15)continue;
                double z=(a[j][j]-a[i][i])/(2*x);
                double t=std::copysign(1./(std::abs(z)+std::hypot(z,1.)),z);
                double c=1/std::sqrt(1+t*t),s=t*c;
                a[i][i]-=t*x;a[j][j]+=t*x;a[j][i]=a[i][j]=0.;
                for(int k=0;k<K;++k){
                    if(k!=i && k!=j){
                        double v=a[k][i],w=a[k][j];
                        a[i][k]=a[k][i]=c*v-s*w;a[j][k]=a[k][j]=s*v+c*w;
                    }
                    double v=u[k][i],w=u[k][j];u[k][i]=c*v-s*w;u[k][j]=s*v+c*w;
                }
            }
            if(largest<1e-13)break;
        }
        array<int,K> ix;std::iota(ix.begin(),ix.end(),0);
        std::sort(ix.begin(),ix.end(),[&](int i,int j){return a[i][i]>a[j][j];});
        for(int k=0;k<K;++k){
            int v=ix[k];lambda[k]=k==0?0.:std::min(0.,a[v][v]);
            for(int i=0;i<K;++i){
                double z=u[i][v];left[i][k]=z/std::sqrt(pi[i]);
                basis.p[k][i]=z*std::sqrt(pi[i]);
                right[k][i]=z*std::sqrt(pi[i]);
            }
        }
    }
    void transition(double t,int cat,Matrix<K>& out) const {
        out.binary=cat==indel_cat;
        if(out.binary){
            double d=-std::expm1(-gap_decay*t),p=gap_frequency;
            for(int i=0;i<K;++i){
                std::fill(out.p[i],out.p[i]+K,0.f);
                if(i==0){out.p[i][0]=1-p*d;out.p[i][1]=p*d;}
                else if(i==1){out.p[i][0]=(1-p)*d;out.p[i][1]=1-(1-p)*d;}
                else {out.p[i][0]=1-p;out.p[i][1]=p;}
            }
            return;
        }
        bool short_edge=t*rate[cat]<0.05;
        double ex[K];for(int k=0;k<K;++k)ex[k]=short_edge?std::expm1(lambda[k]*t*rate[cat]):std::exp(lambda[k]*t*rate[cat]);
        for(int i=0;i<K;++i){
            double a[K];for(int k=0;k<K;++k)a[k]=left[i][k]*ex[k];
            for(int j=0;j<K;++j){
                double s=short_edge && i==j?1.:0.;for(int k=0;k<K;++k)s+=a[k]*right[k][j];
                out.p[i][j]=std::max(0.,s);
            }
        }
    }
};

struct Pattern {int site,weight;};
inline vector<Pattern> patterns(const Alignment& a) {
    vector<uint64_t> hash(a.length,1469598103934665603ull);
    vector<uint8_t> used(a.length);
    for(const auto& row:a.seq)for(int j=0;j<a.length;++j){
        hash[j]=(hash[j]^row[j])*1099511628211ull;
        used[j]|=row[j]<254;
    }
    std::unordered_multimap<uint64_t,int> map;
    vector<Pattern> p;
    for(int j=0;j<a.length;++j)if(used[j]){
        int old=-1;
        auto range=map.equal_range(hash[j]);
        for(auto it=range.first;it!=range.second;++it){
            int s=p[it->second].site;
            bool match=true;
            for(const auto& row:a.seq)if(row[s]!=row[j]){match=false;break;}
            if(match){old=it->second;break;}
        }
        if(old>=0)++p[old].weight;
        else {map.emplace(hash[j],p.size());p.push_back({j,1});}
    }
    if(p.empty())p.push_back({0,1});
    return p;
}
inline vector<Pattern> select_patterns(const vector<Pattern>& p,int limit,int seed=481) {
    if((int)p.size()<=limit)return p;
    // Systematically sample occurrences, retaining the multiplicity of common
    // patterns (especially constant columns) in the reduced alignment.
    vector<Pattern> selected;
    std::mt19937 rng(seed);
    int64_t total=0;
    for(auto s:p)total+=s.weight;
    size_t k=0;int64_t end=p[0].weight;
    for(int j=0;j<limit;++j){
        int64_t lo=int64_t(j)*total/limit,hi=int64_t(j+1)*total/limit;
        int64_t pick=lo+rng()%(hi-lo);
        while(pick>=end)end+=p[++k].weight;
        if(!selected.empty() && selected.back().site==p[k].site)++selected.back().weight;
        else selected.push_back({p[k].site,1});
    }
    return selected;
}

template<int K> double two_taxon_distance(const Alignment& a) {
    Model<K> m(a);
    std::unordered_map<int,int> pairs;
    for(int j=0;j<a.length;++j)if(a.seq[0][j]<254 && a.seq[1][j]<254)
        ++pairs[(int(a.seq[0][j])<<8)|a.seq[1][j]];
    if(pairs.empty())return minlen;
    auto score=[&](double t){
        array<Matrix<K>,4> p;for(int r=0;r<4;++r)m.transition(t,r,p[r]);
        double l=0;
        for(auto [id,n]:pairs){
            uint32_t x=a.mask[id>>8],y=a.mask[id&255];double v=0;
            for(int i=0;i<K;++i)if(x>>i&1u)for(int j=0;j<K;++j)if(y>>j&1u)
                for(int r=0;r<4;++r)v+=m.pi[i]*p[r].p[i][j];
            l+=n*std::log(std::max(v,1e-100));
        }
        return l;
    };
    double lo=minlen,hi=maxlen;
    for(int it=0;it<36;++it){
        double u=(2*lo+hi)/3,v=(lo+2*hi)/3;
        if(score(u)>score(v))hi=v;else lo=u;
    }
    double mid=(lo+hi)/2;
    if(score(minlen)>=score(mid))return minlen;
    if(score(maxlen)>score(mid))return maxlen;
    return mid;
}
