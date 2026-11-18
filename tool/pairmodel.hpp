#pragma once
#include "start.hpp"
#include "model.hpp"

template<int K> Tree rate_start(const Alignment& a,const Model<K>& model,const vector<Pattern>& patterns,
                                const vector<int8_t>& modes,const vector<Pattern>& gap_patterns={}) {
    constexpr int grid=192,classes=3;
    array<int,K> cls{};
    if constexpr(K==4)cls={0,1,0,1};
    else {
        string alphabet="ARNDCQEGHILKMFPSTWYV";
        const array<string,6> groups={"AGPST","DENQ","HKR","ILMV","FWY","C"};
        for(int j=0;j<6;++j)for(char c:groups[j])cls[alphabet.find(c)]=j;
    }
    // Each observed pair belongs to one of three exhaustive categories.
    // Their probabilities are sums of stationary GTR or LG joint probabilities.
    double co[classes][K]{};
    for(int i=0;i<K;++i)for(int j=0;j<K;++j){
        int c=i==j?0:(cls[i]==cls[j]?1:2);
        for(int k=0;k<K;++k)co[c][k]+=model.pi[i]*model.left[i][k]*model.right[k][j];
    }
    array<double,grid> axis;
    float score[grid][6][classes];
    for(int j=0;j<grid;++j){
        axis[j]=std::exp(std::log(2e-5)+j*std::log(18./2e-5)/(grid-1));
        for(int c=0;c<classes;++c){
            double prob=0,grad=0;
            for(int r=0;r<4;++r){
                double p=0,g=0;
                for(int k=0;k<K;++k){
                    double z=model.lambda[k]*model.rate[r],q=co[c][k]*std::exp(z*axis[j]);
                    p+=q;g+=z*q;
                }
                score[j][r][c]=g/std::max(1e-16,p);prob+=p;grad+=g;
            }
            score[j][4][c]=grad/std::max(1e-16,prob);
        }
        double f=model.gap_frequency,decay=model.gap_decay;
        double rem=std::exp(-decay*axis[j]);
        score[j][5][0]=-f*decay*rem/(1-f+f*rem);
        score[j][5][1]=-(1-f)*decay*rem/(f+(1-f)*rem);
        score[j][5][2]=decay*rem/(-std::expm1(-decay*axis[j]));
    }
    auto sample=select_patterns(patterns,a.n>3000?3072:14000,5918);
    array<vector<int>,5> groups;
    for(auto s:sample){
        int r=modes.empty()?-1:modes[s.site];
        // Do not let a repetitive alignment grow an unbounded bit vector.
        int reps=std::min(s.weight,12000);
        for(int j=0;j<reps;++j)groups[r<0?4:r].push_back(s.site);
    }
    array<int,6> offsets{};for(int r=0;r<5;++r)offsets[r+1]=offsets[r]+(groups[r].size()+63)/64;
    int words=offsets[5],bits=K==4?2:5,gb=K==4?0:3,stride=words*(bits+gb+1);
    vector<uint64_t> packed(size_t(a.n)*stride);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<a.n;++i){
        auto* row=packed.data()+size_t(i)*stride;
        for(int r=0;r<5;++r)for(int j=0;j<(int)groups[r].size();++j){
            int c=a.seq[i][groups[r][j]];if(c>=K)continue;
            uint64_t b=1ull<<(j%64);int w=offsets[r]+j/64;
            row[w]|=b;
            for(int k=0;k<bits;++k)if(c&(1<<k))row[(k+1)*words+w]|=b;
            for(int k=0;k<gb;++k)if(cls[c]&(1<<k))row[(bits+k+1)*words+w]|=b;
        }
    }
    int gap_words=(gap_patterns.size()+63)/64;
    vector<uint64_t> gap_bits(size_t(a.n)*2*gap_words);
    if(gap_words){
        #pragma omp parallel for schedule(static)
        for(int i=0;i<a.n;++i){
            auto* known=gap_bits.data()+size_t(i)*2*gap_words;
            auto* present=known+gap_words;
            for(int j=0;j<(int)gap_patterns.size();++j){
                int c=a.seq[i][gap_patterns[j].site];uint64_t mask=1ull<<(j%64);
                if(c<2)known[j/64]|=mask;
                if(c==1)present[j/64]|=mask;
            }
        }
    }
    DistanceMatrix d(a.n),var(a.n);
    int missing=0;
    #pragma omp parallel for schedule(dynamic,4) reduction(+:missing)
    for(int i=0;i<a.n;++i){
        const auto* x=packed.data()+size_t(i)*stride;
        for(int j=0;j<i;++j){
            const auto* y=packed.data()+size_t(j)*stride;
            float cnt[6][classes]{};int nobs=0,ndiff=0;
            for(int r=0;r<5;++r){
                int valid=0,diff=0,radical=0;
                for(int w=offsets[r];w<offsets[r+1];++w){
                    uint64_t observed=x[w]&y[w],colour=x[words+w]^y[words+w];
                    uint64_t unequal=colour|(x[2*words+w]^y[2*words+w]);
                    if constexpr(K==20){
                        unequal|=(x[3*words+w]^y[3*words+w])|(x[4*words+w]^y[4*words+w])|(x[5*words+w]^y[5*words+w]);
                        colour=(x[6*words+w]^y[6*words+w])|(x[7*words+w]^y[7*words+w])|(x[8*words+w]^y[8*words+w]);
                    }
                    valid+=__builtin_popcountll(observed);diff+=__builtin_popcountll(unequal&observed);
                    radical+=__builtin_popcountll(colour&observed);
                }
                cnt[r][0]=valid-diff;cnt[r][1]=diff-radical;cnt[r][2]=radical;nobs+=valid;ndiff+=diff;
            }
            if(gap_words){
                auto* xi=gap_bits.data()+size_t(i)*2*gap_words;
                auto* xj=gap_bits.data()+size_t(j)*2*gap_words;
                int n=0,ones=0,unequal=0;
                for(int w=0;w<gap_words;++w){
                    auto valid=xi[w]&xj[w],pi=xi[w+gap_words],pj=xj[w+gap_words];
                    n+=__builtin_popcountll(valid);ones+=__builtin_popcountll(pi&pj);
                    unequal+=__builtin_popcountll(valid&(pi^pj));
                }
                cnt[5][0]=n-ones-unequal;cnt[5][1]=ones;cnt[5][2]=unequal;
                nobs+=n;ndiff+=unequal;
            }
            auto deriv=[&](int g){
                // Very weak exponential regularization controls saturated pairs.
                float s=-0.22f;
                for(int r=0;r<5;++r)for(int k=0;k<classes;++k)s+=cnt[r][k]*score[g][r][k];
                if(gap_words)for(int k=0;k<classes;++k)s+=cnt[5][k]*score[g][5][k];
                return s;
            };
            double dist=0.;
            if(ndiff){
                int lo=0,hi=grid-1;
                while(hi-lo>1){int mid=(lo+hi)/2;if(deriv(mid)>0)lo=mid;else hi=mid;}
                double xlo=deriv(lo),xhi=deriv(hi);
                double frac=xlo==xhi?0.5:std::clamp(xlo/(xlo-xhi),0.,1.);
                dist=axis[lo]+frac*(axis[hi]-axis[lo]);
            }
            if(!nobs){dist=-1;++missing;}
            d.at(i,j)=d.at(j,i)=dist;
            double vv=std::max(0.001,dist)/std::sqrt(std::max(1,nobs));
            var.at(i,j)=var.at(j,i)=vv;
        }
    }
    if(missing)d=bridge_missing(d,&var);
    return join_distances(std::move(d),std::move(var));
}
