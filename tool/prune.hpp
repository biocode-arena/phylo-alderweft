#pragma once
#include "model.hpp"

constexpr int W=8;
using Floats=float __attribute__((vector_size(W*4)));
using Ints=int __attribute__((vector_size(W*4)));
inline Floats splat(float x) {Floats z{};return z+x;}
inline Ints isplat(int x) {Ints z{};return z+x;}
constexpr double logscale=32*0.6931471805599453094;
inline Floats scale_factor(Ints delta) {
    // A shift of four units already takes an O(1) contribution below 2^-128.
    Ints safe=delta<4?delta:isplat(0);
    Ints bits=(delta<4)?((isplat(127)-32*safe)<<23):isplat(0);
    Floats f;std::memcpy(&f,&bits,sizeof(f));return f;
}
inline double weighted_log(Floats x,Floats weights) {
    double s=0;
    for(int l=0;l<W;++l)if(weights[l]!=0)s+=weights[l]*std::log(std::max(double(x[l]),1e-35));
    return s;
}
inline double hsum(Floats x) {
    double s=0.;for(int l=0;l<W;++l)s+=x[l];
    return s;
}
template<int K> struct alignas(32) Block {Floats x[K];Ints scale;};
template<int K> struct alignas(32) Terms {Floats h[K];};
template<int K> inline void product(const Block<K>& a,const Block<K>& b,Block<K>& c) {
    Floats largest{};
    for(int i=0;i<K;++i){
        c.x[i]=a.x[i]*b.x[i];largest=c.x[i]>largest?c.x[i]:largest;
    }
    Ints small=largest<splat(0x1p-32f);
    const Ints zeros{};
    if(__builtin_expect(std::memcmp(&small,&zeros,sizeof(small))!=0,0)) {
        Ints bits;std::memcpy(&bits,&largest,sizeof(bits));
        Ints shifts=(isplat(127)-(bits>>23))>>5;
        shifts=shifts>isplat(3)?isplat(3):shifts;
        shifts=small?shifts:isplat(0);
        bits=(isplat(127)+32*shifts)<<23;
        Floats scale;std::memcpy(&scale,&bits,sizeof(scale));
        for(int i=0;i<K;++i)c.x[i]*=scale;
        c.scale=a.scale+b.scale+shifts;return;
    }
    c.scale=a.scale+b.scale;
}
template<int K> inline void transfer(const Matrix<K>& matrix,const Block<K>& a,Block<K>& b) {
    if(matrix.binary){
        b.x[0]=a.x[0]*matrix.p[0][0]+a.x[1]*matrix.p[0][1];
        b.x[1]=a.x[0]*matrix.p[1][0]+a.x[1]*matrix.p[1][1];
        Floats mix=a.x[0]*matrix.p[2][0]+a.x[1]*matrix.p[2][1];
        for(int i=2;i<K;++i)b.x[i]=mix;
        b.scale=a.scale;return;
    }
    for(int i=0;i<K;++i){
        Floats s=a.x[0]*matrix.p[i][0];
        for(int j=1;j<K;++j)s+=a.x[j]*matrix.p[i][j];
        b.x[i]=s;
    }
    b.scale=a.scale;
}

struct Group {
    array<int,W> pos;
    Floats weight;
    int first,cat,count;
};
struct Layout {
    vector<Group> groups;
    vector<int> category,active;
    void set_active() {
        array<bool,num_categories> seen{};
        for(int c:category)seen[c]=true;
        active.clear();for(int c=0;c<num_categories;++c)if(seen[c])active.push_back(c);
    }
    int blocks() const {return category.size();}
    Layout()=default;
    Layout slice(int start,int end) const {
        Layout sub;
        int begin_block=groups[start].first;
        int end_block=end==int(groups.size())?blocks():groups[end].first;
        sub.groups.assign(groups.begin()+start,groups.begin()+end);
        sub.category.assign(category.begin()+begin_block,category.begin()+end_block);
        for(auto& g:sub.groups)g.first-=begin_block;
        sub.set_active();return sub;
    }
    // mode[site] is -1 for a four-category mixture or 0..3 for a fixed category.
    Layout(const vector<Pattern>& p,const vector<int8_t>& mode={},int rates=4) {
        for(int cat=-1;cat<num_categories;++cat){
            Group g{};int lanes=0;
            auto push=[&](){
                for(int l=lanes;l<W;++l){g.pos[l]=g.pos[0];g.weight[l]=0.;}
                g.first=category.size();g.cat=std::max(0,cat);g.count=cat<0?rates:1;
                for(int r=0;r<g.count;++r)category.push_back(g.cat+r);
                groups.push_back(g);lanes=0;
            };
            for(auto it:p)if((mode.empty()?-1:mode[it.site])==cat){
                g.pos[lanes]=it.site;g.weight[lanes]=it.weight;
                if(++lanes==W)push();
            }
            if(lanes)push();
        }
        set_active();
    }
};

struct Step {int edge,slot,leaf,a,b;};
struct EdgeInfo {int e,tip=-1,a=-1,b=-1;};
struct Eval {double logl=0,d1=0,d2=0;};
struct Optimum {double length,logl;};
template<int K> class Pruner {
public:
    const Alignment& aln;
    Tree& tree;
    Model<K>& model;
    Layout layout;
    const int ng,nb;
    vector<array<uint8_t,W>> tips;
    vector<const Block<K>*> profiles;
    vector<int> rows;
    vector<uint8_t> empty_tip,empty_component;
    Block<K> unit;
    vector<Step> steps;
    using MatrixBank=vector<array<Matrix<K>,num_categories>>;
    MatrixBank matrices;
    vector<double> matrix_lengths;
    uint64_t matrix_key=0;
    vector<Block<K>> messages;
    vector<int> slot;
    vector<EdgeInfo> ends;
    int nup=0;
    Pruner(const Alignment& a,Tree& t,Model<K>& m,const vector<Pattern>& p,const vector<int8_t>& mode={},bool upward_only=false):
        Pruner(a,t,m,Layout(p,mode,m.categories),{},{},upward_only) {}
    Pruner(const Alignment& a,Tree& t,Model<K>& m,Layout panel,vector<int> mapping,
           vector<const Block<K>*> exterior,bool upward_only=false):
        aln(a),tree(t),model(m),layout(std::move(panel)),ng(layout.groups.size()),nb(layout.blocks()),
        tips(size_t(t.n)*ng),profiles(std::move(exterior)),rows(std::move(mapping)) {
        if(rows.empty()){rows.resize(t.n);std::iota(rows.begin(),rows.end(),0);}
        for(auto& x:unit.x)x=splat(1.);
        unit.scale=Ints{};
        empty_tip.resize(size_t(t.n)*ng);
        #pragma omp parallel for if(t.n*ng>3000) schedule(static)
        for(int i=0;i<t.n;++i)if(rows[i]>=0)for(int g=0;g<ng;++g){
            bool empty=true;auto& codes=tips[size_t(i)*ng+g];
            for(int l=0;l<W;++l){
                int c=a.seq[rows[i]][layout.groups[g].pos[l]];
                codes[l]=c>=254?255:c;empty&=c>=254;
            }
            empty_tip[size_t(i)*ng+g]=empty;
        }
        if(!profiles.empty()){
            for(int i=0;i<t.n;++i)if(profiles[i])for(int g=0;g<ng;++g){
                const auto& gr=layout.groups[g];bool empty=true;
                for(int r=0;r<gr.count && empty;++r)
                    empty=std::memcmp(profiles[i]+gr.first+r,&unit,sizeof(unit))==0;
                empty_tip[size_t(i)*ng+g]=empty;
            }
        }
        if(std::find(empty_tip.begin(),empty_tip.end(),uint8_t(1))==empty_tip.end())empty_tip.clear();
        plan();
        messages.resize(size_t(upward_only?nup:steps.size())*nb);
    }
    int arc(int edge,int from) const {return 2*edge+(tree.edges[edge].v==from);}
    void plan() {
        steps.clear();
        slot.assign(2*tree.edges.size(),-1);ends.resize(slot.size());
        int root=tree.n;
        vector<int> parent(tree.nodes.size(),-1),order={root};
        for(size_t i=0;i<order.size();++i){
            int u=order[i];
            if(u<tree.n)continue;
            for(int e:tree.nodes[u].edge)if(e!=parent[u]){
                int v=tree.other(e,u);parent[v]=e;order.push_back(v);
            }
        }
        auto add=[&](int from,int e){
            int id=arc(e,from),idx=steps.size();slot[id]=idx;
            Step s{e,idx,from<tree.n?from:-1,-1,-1};
            if(s.leaf<0)for(int k:tree.nodes[from].edge)if(k!=e) {
                int input=slot[arc(k,from)^1];
                if(s.a<0)s.a=input;else s.b=input;
            }
            steps.push_back(s);
        };
        for(int j=int(order.size())-1;j>0;--j)add(order[j],parent[order[j]]);
        nup=steps.size();
        for(size_t j=1;j<order.size();++j){
            int u=order[j],e=parent[u];if(u>=tree.n)add(tree.other(e,u),e);
        }
        for(int id=0;id<(int)ends.size();++id){
            int e=id/2,u=id%2?tree.edges[e].v:tree.edges[e].u;
            EdgeInfo x;x.e=e;
            if(u<tree.n)x.tip=u;
            else for(int k:tree.nodes[u].edge)if(k!=e){
                int s=slot[arc(k,u)^1];if(x.a<0)x.a=s;else x.b=s;
            }
            ends[id]=x;
        }
        if(!empty_tip.empty()){
            empty_component.resize(size_t(steps.size())*ng);
            for(const auto& s:steps){
                auto* dst=empty_component.data()+size_t(s.slot)*ng;
                if(s.leaf>=0)std::memcpy(dst,empty_tip.data()+size_t(s.leaf)*ng,ng);
                else {
                    const auto* a=empty_component.data()+size_t(s.a)*ng;
                    const auto* b=empty_component.data()+size_t(s.b)*ng;
                    for(int g=0;g<ng;++g)dst[g]=a[g]&b[g];
                }
            }
        }
    }
    const Block<K>* ptr(int s) const {return messages.data()+size_t(s)*nb;}
    Block<K>* ptr(int s){return messages.data()+size_t(s)*nb;}
    void prepare_matrices(double multiplier=1.,const vector<int>* required=nullptr) {
        const auto& active=required?*required:layout.active;
        uint64_t key=1469598103934665603ull;
        auto hash=[&](double x){
            uint64_t bits;std::memcpy(&bits,&x,sizeof(x));key=(key^bits)*1099511628211ull;
        };
        for(auto x:model.pi)hash(x);
        for(auto x:model.lambda)hash(x);
        for(auto& row:model.right)for(double x:row)hash(x);
        for(int r:active){hash(r);if(r<indel_cat)hash(model.rate[r]);}
        hash(model.gap_frequency);hash(model.gap_decay);
        bool renew=key!=matrix_key || matrices.size()!=tree.edges.size();
        matrices.resize(tree.edges.size());matrix_lengths.resize(tree.edges.size());matrix_key=key;
        #pragma omp parallel for schedule(static) if(tree.n>40)
        for(int e=0;e<(int)tree.edges.size();++e){
            double t=tree.edges[e].t*multiplier;
            if(renew || matrix_lengths[e]!=t){
                for(int r:active)model.transition(t,r,matrices[e][r]);
                matrix_lengths[e]=t;
            }
        }
    }
    void leaf(int tip,int group,int block,const Matrix<K>* mat,Block<K>& out) const {
        if(!empty_tip.empty() && empty_tip[size_t(tip)*ng+group]){out=unit;return;}
        if(!profiles.empty() && profiles[tip]) {
            if(mat)transfer(*mat,profiles[tip][block],out);
            else out=profiles[tip][block];
            return;
        }
        const auto& c=tips[size_t(tip)*ng+group];
        uint64_t codes;std::memcpy(&codes,c.data(),8);
        out.scale=Ints{};
        if(codes==UINT64_MAX){
            for(int i=0;i<K;++i)out.x[i]=splat(1.);
            return;
        }
        if(mat) {
            for(int l=0;l<W;++l) {
                int state=c[l];
                if(state<K)for(int i=0;i<K;++i)out.x[i][l]=mat->p[i][state];
                else if(state==255)for(int i=0;i<K;++i)out.x[i][l]=1.;
                else {
                    uint32_t mask=aln.mask[state];
                    for(int i=0;i<K;++i){
                        float sum=0.;for(int j=0;j<K;++j)if(mask>>j&1u)sum+=mat->p[i][j];
                        out.x[i][l]=sum;
                    }
                }
            }
        } else {
            Ints masks;for(int l=0;l<W;++l)masks[l]=aln.mask[c[l]];
            for(int i=0;i<K;++i)out.x[i]=((masks>>i)&1)?splat(1.):splat(0.);
        }
    }
    void fill(bool both=true,double multiplier=1.,bool prepare=true) {
        if(prepare)prepare_matrices(multiplier);
        const int count=both?steps.size():nup;
        int chunk=std::clamp((ng+omp_get_max_threads()-1)/omp_get_max_threads(),1,K==4?32:12);
        #pragma omp parallel for schedule(static)
        for(int g0=0;g0<ng;g0+=chunk) {
            int ge=std::min(ng,g0+chunk);
            int b0=layout.groups[g0].first,be=ge==ng?nb:layout.groups[ge].first;
            for(int z=0;z<count;++z) {
                const auto& s=steps[z];
                auto* dst=ptr(s.slot);
                const auto& mat=matrices[s.edge];
                if(s.leaf>=0) {
                    for(int g=g0;g<ge;++g){
                        auto& group=layout.groups[g];
                        for(int r=0;r<group.count;++r)leaf(s.leaf,g,group.first+r,&mat[group.cat+r],dst[group.first+r]);
                    }
                } else {
                    const auto* a=ptr(s.a);const auto* b=ptr(s.b);
                    if(empty_component.empty()){
                        for(int i=b0;i<be;++i){
                            Block<K> raw;product(a[i],b[i],raw);transfer(mat[layout.category[i]],raw,dst[i]);
                        }
                    } else {
                        const auto* ea=empty_component.data()+size_t(s.a)*ng;
                        const auto* eb=empty_component.data()+size_t(s.b)*ng;
                        for(int g=g0;g<ge;++g){
                            const auto& gr=layout.groups[g];
                            if(ea[g] && eb[g])std::fill(dst+gr.first,dst+gr.first+gr.count,unit);
                            else if(ea[g] || eb[g]){
                                const auto* child=ea[g]?b:a;
                                for(int k=0;k<gr.count;++k)transfer(mat[gr.cat+k],child[gr.first+k],dst[gr.first+k]);
                            } else for(int k=0;k<gr.count;++k){
                                int i=gr.first+k;Block<K> raw;product(a[i],b[i],raw);transfer(mat[gr.cat+k],raw,dst[i]);
                            }
                        }
                    }
                }
            }
        }
    }
    Floats root_values(int b,const array<const Block<K>*,3>& in,Ints& scale) const {
        Block<K> tmp;product(in[0][b],in[1][b],tmp);
        Floats l{};
        if(layout.category[b]==indel_cat){
            l=float(1-model.gap_frequency)*tmp.x[0]*in[2][b].x[0]+float(model.gap_frequency)*tmp.x[1]*in[2][b].x[1];
        } else for(int k=0;k<K;++k)l+=float(model.pi[k])*tmp.x[k]*in[2][b].x[k];
        scale=tmp.scale+in[2][b].scale;return l;
    }
    double root_score(vector<Posterior>* posterior=nullptr,vector<double>* site_logl=nullptr) const {
        int root=tree.n;array<const Block<K>*,3> in;
        for(int j=0;j<3;++j)in[j]=ptr(slot[arc(tree.nodes[root].edge[j],root)^1]);
        return score_messages(in,posterior,site_logl);
    }
    double score_messages(const array<const Block<K>*,3>& in,vector<Posterior>* posterior=nullptr,
                          vector<double>* site_logl=nullptr) const {
        vector<double> totals(ng);const double log_categories=std::log(double(model.categories));
        #pragma omp parallel for schedule(static) if(ng>32 && !omp_in_parallel())
        for(int g=0;g<ng;++g){
            const auto& gr=layout.groups[g];Floats v[max_rates];Ints sc[max_rates];
            for(int r=0;r<gr.count;++r)v[r]=root_values(gr.first+r,in,sc[r]);
            for(int l=0;l<W;++l)if(gr.weight[l]){
                int low=sc[0][l];
                for(int r=1;r<gr.count;++r)low=std::min(low,int(sc[r][l]));
                double q[max_rates]{},sum=0.;
                for(int r=0;r<gr.count;++r){
                    q[r]=std::ldexp(double(v[r][l]),-32*(sc[r][l]-low));sum+=q[r];
                }
                double ln=std::log(std::max(sum,1e-280))-low*logscale-(gr.cat==indel_cat?0.:log_categories);
                totals[g]+=gr.weight[l]*ln;
                if(site_logl)(*site_logl)[gr.pos[l]]=ln;
                if(posterior && gr.cat!=indel_cat && sum>0)for(int r=0;r<gr.count;++r)
                    (*posterior)[gr.pos[l]][gr.cat+r]=q[r]/sum;
            }
        }
        return std::accumulate(totals.begin(),totals.end(),0.);
    }
    void raw(const EdgeInfo& x,int g,int b,Block<K>& dest) const {
        if(x.tip>=0)leaf(x.tip,g,b,nullptr,dest);
        else product(ptr(x.a)[b],ptr(x.b)[b],dest);
    }
    void coefficients(const Block<K>& a,const Block<K>& b,int cat,Terms<K>& out) const {
        if(cat==indel_cat){
            double f=model.gap_frequency;
            out.h[0]=float(1-f)*a.x[0]*b.x[0]+float(f)*a.x[1]*b.x[1];
            out.h[1]=float(f*(1-f))*(a.x[0]-a.x[1])*(b.x[0]-b.x[1]);
            for(int i=2;i<K;++i)out.h[i]=Floats{};
            return;
        }
        Floats l0{};
        for(int i=0;i<K;++i)l0+=float(model.pi[i])*a.x[i]*b.x[i];
        out.h[0]=l0;
        for(int k=1;k<K;++k){
            Floats p=a.x[0]*model.basis.p[k][0],q=b.x[0]*model.basis.p[k][0];
            for(int i=1;i<K;++i){p+=a.x[i]*model.basis.p[k][i];q+=b.x[i]*model.basis.p[k][i];}
            out.h[k]=p*q;
        }
    }
    template<class Sides> double spectrum(vector<Terms<K>>& spec,Sides sides) const {
        spec.resize(nb);
        double offset=0.;
        for(int g=0;g<ng;++g){
            const auto& gr=layout.groups[g];Ints scales[max_rates],lowest;
            for(int r=0;r<gr.count;++r){
                int b=gr.first+r;Block<K> a,c;
                sides(g,b,a,c);
                scales[r]=a.scale+c.scale;
                if(r==0)lowest=scales[r];else lowest=lowest<scales[r]?lowest:scales[r];
                coefficients(a,c,gr.cat+r,spec[b]);
            }
            for(int l=0;l<W;++l)offset-=gr.weight[l]*double(lowest[l])*logscale;
            if(gr.count>1)for(int r=0;r<gr.count;++r){
                Floats f=scale_factor(scales[r]-lowest);
                for(auto& h:spec[gr.first+r].h)h*=f;
            }
        }
        return offset;
    }
    double edge_spectrum(int e,vector<Terms<K>>& s) const {
        const auto& a=ends[2*e];const auto& b=ends[2*e+1];
        return spectrum(s,[&](int g,int j,Block<K>& x,Block<K>& y){raw(a,g,j,x);raw(b,g,j,y);});
    }

    template<bool Score,bool Deriv> Eval eval(const vector<Terms<K>>& terms,double t) const {
        float val[num_categories][K],d1[num_categories][K],d2[num_categories][K];
        for(int r:layout.active)for(int k=1;k<K;++k){
            double z=r==indel_cat?(k==1?-model.gap_decay:0.):model.lambda[k]*model.rate[r];
            double exm1=std::expm1(z*t);
            val[r][k]=exm1;d1[r][k]=(1.+exm1)*z;d2[r][k]=(1.+exm1)*z*z;
        }
        Eval out;
        for(const auto& g:layout.groups) {
            Floats lik{},first{},second{};
            for(int r=0;r<g.count;++r){
                auto& h=terms[g.first+r].h;int cat=g.cat+r;
                lik+=h[0];
                for(int k=1;k<K;++k){
                    lik+=h[k]*val[cat][k];
                    if constexpr(Deriv){first+=h[k]*d1[cat][k];second+=h[k]*d2[cat][k];}
                }
            }
            lik=lik>splat(1e-35f)?lik:splat(1e-35f);
            if constexpr(Score)out.logl+=weighted_log(lik,g.weight);
            if constexpr(Deriv){
                Floats inv=splat(1.)/lik;
                Floats grad=first*inv;
                out.d1+=hsum(g.weight*grad);out.d2+=hsum(g.weight*(second*inv-grad*grad));
            }
        }
        return out;
    }
    Optimum optimize(const vector<Terms<K>>& terms,double t,bool score=true,int maxit=9) const {
        double lo=minlen,hi=maxlen;
        for(int it=0;it<maxit;++it) {
            auto p=eval<false,true>(terms,t);
            if(p.d1>0.)lo=t;else hi=t;
            if(hi-lo<2e-6 || std::abs(p.d1)<1e-5)break;
            double x=p.d2<0?t-p.d1/p.d2:(p.d1>0?2*t+0.02:t*0.4);
            if(x<lo)x=lo==minlen?minlen:0.5*(t+lo);
            if(x>hi)x=hi==maxlen?std::min(maxlen,2*t+0.1):0.5*(t+hi);
            x=std::min(x,3*t+0.12);
            if(std::abs(t-x)<2e-5*(0.05+t)){t=x;break;}
            t=x;
        }
        return {t,score?eval<true,false>(terms,t).logl:0.};
    }
};

// A prescreen uses exactly the same states, category assignments, and outside
// conditionals on a stratified subset of SIMD site groups.
template<int K> struct SamplePanel {
    vector<vector<Block<K>>> exterior;
    std::unique_ptr<Pruner<K>> engine;
    SamplePanel(const Pruner<K>& parent,int sites,unsigned seed) {
        int samples=std::min(parent.ng,std::max(1,sites/W));
        Layout subset;vector<int> indices;
        std::mt19937 rng(seed);
        for(int j=0;j<samples;++j){
            int lo=j*parent.ng/samples,hi=(j+1)*parent.ng/samples;
            Group g=parent.layout.groups[lo+rng()%(hi-lo)];
            int source=g.first;g.first=indices.size();
            for(int r=0;r<g.count;++r){indices.push_back(source+r);subset.category.push_back(g.cat+r);}
            subset.groups.push_back(g);
        }
        subset.set_active();
        vector<const Block<K>*> profiles;
        if(!parent.profiles.empty()){
            exterior.resize(parent.tree.n);profiles.resize(parent.tree.n,nullptr);
            for(int i=0;i<parent.tree.n;++i)if(parent.profiles[i]){
                exterior[i].reserve(indices.size());
                for(int b:indices)exterior[i].push_back(parent.profiles[i][b]);
                profiles[i]=exterior[i].data();
            }
        }
        engine=std::make_unique<Pruner<K>>(parent.aln,parent.tree,parent.model,std::move(subset),parent.rows,profiles);
    }
};
template<int K> double unnormalized_score(Pruner<K>& p,double root) {
    double total=root,log_prior=std::log(double(p.model.categories));
    for(const auto& g:p.layout.groups)if(g.cat!=indel_cat)total+=hsum(g.weight)*log_prior;
    return total;
}
