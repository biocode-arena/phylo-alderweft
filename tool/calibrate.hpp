#pragma once
#include "search.hpp"

// A taxon-induced tree retains path lengths when degree-two vertices disappear.
inline std::pair<Alignment,Tree> calibration_sample(const Alignment& a,const Tree& t,
                                                   const vector<Pattern>& sites,int limit) {
    vector<int> selected(t.n);
    std::iota(selected.begin(),selected.end(),0);
    if(t.n>limit){
        std::mt19937 rng(111073);
        std::shuffle(selected.begin(),selected.end(),rng);selected.resize(limit);
        std::sort(selected.begin(),selected.end());
    }
    Alignment b;b.n=selected.size();b.length=sites.size();b.states=a.states;b.freq=a.freq;b.mask=a.mask;
    Tree small(b.n);
    vector<int> remap(t.nodes.size(),-1),degree(t.nodes.size()),queue;
    for(int i=0;i<b.n;++i){
        int u=selected[i];remap[u]=i;
        b.names.push_back(a.names[u]);b.seq.emplace_back();
        for(auto s:sites)b.seq.back().push_back(a.seq[u][s.site]);
    }
    for(int i=0;i<(int)t.nodes.size();++i){
        degree[i]=t.nodes[i].degree;
        if(i<t.n && remap[i]<0)queue.push_back(i);
    }
    for(size_t j=0;j<queue.size();++j){
        int u=queue[j];degree[u]=0;
        for(int k=0;k<t.nodes[u].degree;++k){
            int v=t.other(t.nodes[u].edge[k],u);
            if(degree[v]>0 && --degree[v]==1 && remap[v]<0)queue.push_back(v);
        }
    }
    int next=b.n;
    for(int u=t.n;u<(int)t.nodes.size();++u)if(degree[u]==3)remap[u]=next++;
    for(int u=0;u<(int)t.nodes.size();++u)if(remap[u]>=0){
        for(int k=0;k<t.nodes[u].degree;++k){
            int e=t.nodes[u].edge[k],v=t.other(e,u);double len=t.edges[e].t;
            if(degree[v]==0)continue;
            while(remap[v]<0){
                int continuation=-1;
                for(int j:t.nodes[v].edge)if(j!=e && degree[t.other(j,v)]>0)continuation=j;
                if(continuation<0)throw std::runtime_error("invalid induced path");
                e=continuation;v=t.other(e,v);len+=t.edges[e].t;
            }
            if(remap[u]<remap[v])small.link(remap[u],remap[v],len);
        }
    }
    return {std::move(b),std::move(small)};
}

// Fit exchangeability ratios, gamma shape and tree scale by bounded BFGS.
template<int K,bool FitFrequencies=false> double fit_parameters(Pruner<K>& p,int iterations) {
    auto& m=p.model;
    constexpr int M=K==4?(FitFrequencies?10:7):2;
    using V=array<double,M>;
    V x{},lower{},upper{};
    if constexpr(K==4)for(int i=0;i<5;++i){x[i]=std::log(m.exchange[i]/m.exchange[5]);lower[i]=-4.5;upper[i]=4.5;}
    if constexpr(K==4 && FitFrequencies)for(int i=0;i<3;++i){
        lower[5+i]=-9.;upper[5+i]=9.;
        x[5+i]=std::clamp(std::log(m.pi[i]/m.pi[3]),lower[5+i],upper[5+i]);
    }
    x[M-2]=std::log(m.alpha);lower[M-2]=std::log(0.08);upper[M-2]=std::log(20.);
    lower[M-1]=std::log(0.12);upper[M-1]=std::log(5.);
    auto set=[&](const V& v){
        if constexpr(K==4){
            for(int j=0;j<5;++j)m.exchange[j]=std::exp(v[j]);
            m.exchange[5]=1.;
        }
        if constexpr(K==4 && FitFrequencies){
            m.pi[3]=1.;for(int i=0;i<3;++i)m.pi[i]=std::exp(v[5+i]);
            double z=std::accumulate(m.pi.begin(),m.pi.end(),0.);for(auto& a:m.pi)a/=z;
        }
        m.alpha=std::exp(v[M-2]);m.update();
    };
    auto value=[&](const V& v){
        set(v);p.fill(false,std::exp(v[M-1]));return -p.root_score();
    };
    double f=value(x);
    array<V,M> H{};
    auto gradient=[&](const V& v,double base,bool first){
        V grad;
        for(int j=0;j<M;++j) {
            V probe=v;
            double delta=first?0.035:0.006;
            probe[j]+=delta;double plus=value(probe);
            probe[j]-=2*delta;double minus=value(probe);
            grad[j]=(plus-minus)/(2*delta);
            if(first)H[j][j]=1./std::max(0.2,(plus+minus-2*base)/(delta*delta));
        }
        return grad;
    };
    V g=gradient(x,f,true);
    for(int it=0;it<iterations;++it) {
        V dir{};double largest=0.;
        for(int j=0;j<M;++j){
            for(int k=0;k<M;++k)dir[j]-=H[j][k]*g[k];
            if((x[j]<=lower[j]+1e-9 && dir[j]<0)||(x[j]>=upper[j]-1e-9 && dir[j]>0))dir[j]=0.;
            largest=std::max(largest,std::abs(dir[j]));
        }
        if(largest<0.001)break;
        double step=std::min(1.,1./largest);
        V xnew{};double fn=f;
        for(int line=0;line<12;++line,step*=0.5) {
            for(int j=0;j<M;++j)xnew[j]=std::clamp(x[j]+step*dir[j],lower[j],upper[j]);
            fn=value(xnew);if(fn<f-0.0003)break;
        }
        if(fn>=f-0.0003)break;
        V gn=gradient(xnew,fn,false),s{},y{},hy{};
        for(int j=0;j<M;++j){s[j]=xnew[j]-x[j];y[j]=gn[j]-g[j];}
        double ys=std::inner_product(y.begin(),y.end(),s.begin(),0.);
        if(ys>1e-10){
            for(int j=0;j<M;++j)hy[j]=std::inner_product(H[j].begin(),H[j].end(),y.begin(),0.);
            double yhy=std::inner_product(y.begin(),y.end(),hy.begin(),0.);
            for(int j=0;j<M;++j)for(int k=0;k<M;++k)
                H[j][k]+=(1.+yhy/ys)*s[j]*s[k]/ys-(hy[j]*s[k]+s[j]*hy[k])/ys;
        }
        x=xnew;g=gn;
        if(f-fn<0.004){f=fn;break;}
        f=fn;
    }
    set(x);
    for(auto& e:p.tree.edges)e.t=length_bound(e.t*std::exp(x[M-1]));
    return -f;
}

template<int K> void calibrate(const Alignment& a,Tree& t,Model<K>& model,const vector<Pattern>& all,
                               bool refine=false) {
    int nt=K==4?360:240,ns=K==4?900:640;
    auto sites=select_patterns(all,ns,refine?397:4519);
    auto [b,sub]=calibration_sample(a,t,sites,nt);
    vector<Pattern> columns;
    for(int j=0;j<(int)sites.size();++j)columns.push_back({j,sites[j].weight});
    Pruner<K> p(b,sub,model,columns);
    double original=0.;for(auto& e:sub.edges)original+=e.t;
    if constexpr(K==20){
        p.fill(false);double lg=p.root_score();auto before=model.pi;
        for(int j=0;j<K;++j)model.pi[j]=a.freq[j];
        model.update();p.fill(false);
        if(p.root_score()<lg+12.){model.pi=before;model.update();}
    }
    if(!refine || t.n>nt)for(int it=0;it<2;++it)branch_sweep(p);
    fit_parameters(p,refine?8:14);
    if(t.n==b.n) {
        for(int e=0;e<(int)t.edges.size();++e){
            auto& ed=t.edges[e];
            for(int j=0;j<sub.nodes[ed.u].degree;++j){
                int k=sub.nodes[ed.u].edge[j];
                if(sub.other(k,ed.u)==ed.v){ed.t=sub.edges[k].t;break;}
            }
        }
    } else {
        double adjusted=0.;for(auto& e:sub.edges)adjusted+=e.t;
        double ratio=std::clamp(adjusted/original,0.45,2.2);
        for(auto& e:t.edges)e.t=length_bound(e.t*ratio);
    }
    std::cerr<<"model alpha "<<model.alpha;
    if constexpr(K==4){std::cerr<<" GTR";for(auto v:model.exchange)std::cerr<<' '<<v;}
    std::cerr<<'\n';
}

template<int K> vector<int8_t> classify(const Alignment& a,Tree& t,Model<K>& model,
                                       const vector<Pattern>& sites,double threshold,vector<int8_t>* relaxed=nullptr,
                                       vector<int8_t>* nearest_rate=nullptr) {
    vector<int8_t> mode(a.length,-1);
    vector<Posterior> posterior(a.length);
    int batch=std::max(8,int(210000000ull/(size_t(a.n)*2*model.categories*(K+1)*4))/8*8);
    typename Pruner<K>::MatrixBank bank;
    for(int first=0;first<(int)sites.size();first+=batch){
        int end=std::min(int(sites.size()),first+batch);
        vector<Pattern> block(sites.begin()+first,sites.begin()+end);
        Pruner<K> p(a,t,model,block,{},true);
        bank.swap(p.matrices);p.fill(false,1.,p.matrices.empty());p.root_score(&posterior);bank.swap(p.matrices);
    }
    if(relaxed)relaxed->assign(a.length,-1);
    if(nearest_rate)nearest_rate->assign(a.length,-1);
    for(auto s:sites){
        const auto& q=posterior[s.site];
        int best=std::max_element(q.begin(),q.end())-q.begin();
        if(q[best]>=threshold)mode[s.site]=best;
        if(relaxed && q[best]>=0.75)(*relaxed)[s.site]=best;
        if(nearest_rate){
            double mean=0;for(int r=0;r<model.categories;++r)mean+=q[r]*model.rate[r];
            int nearest=0;
            for(int r=1;r<model.categories;++r)if(std::abs(model.rate[r]-mean)<std::abs(model.rate[nearest]-mean))nearest=r;
            (*nearest_rate)[s.site]=nearest;
        }
    }
    return mode;
}
