// Randomized Gaussian integration only. The clinical MR engine is in R.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
constexpr int G=6,J=12,Q=4;
constexpr double probs[Q]={.95,.05,.975,.025};
struct State { double bias[2]{}, scale[2]{}; int usable=0; };

int winner(const double* x,const double* threshold) {
    double greatest=-INFINITY; int h=-1;
    for(int j=0;j<G;++j) if(x[j]>=threshold[j] && x[j]>greatest) {greatest=x[j];h=j;}
    return h;
}

// Z has six candidate innovations. Complement-only innovations integrate out.
// Use 2 D_h as a control variate with known first and second moments.
State moments(const double* x,int h,const double* c,const double* nodes,int m,
              const double* load,const double* remainder) {
    State st;
    double sZ[G]{},sF[2]{},sZF[2][G]{};
    int freq[G]{};
    for(int target=0;target<2;++target)
        for(int l=0;l<G;++l) sZF[target][l]=2.*m*load[(target*G+h)*G+l];
    for(int i=0;i<m;++i) {
        const double* d=nodes+i*(J+G);
        double vals[G];
        for(int g=0;g<G;++g) vals[g]=x[g]+d[g];
        int w=winner(vals,c);
        if(w>=0) {++freq[w]; ++st.usable;}
        if(w==h) continue;
        if(w<0) for(int l=0;l<G;++l) sZ[l]-=d[J+l];
        for(int target=0;target<2;++target) {
            int off=G*target;
            double change=w<0 ? -2.*d[off+h] : d[off+w]-d[off+h];
            sF[target]+=change;
            for(int l=0;l<G;++l) sZF[target][l]+=change*d[J+l];
        }
    }
    if(!st.usable) return st;
    double inv=1./st.usable;
    for(int target=0;target<2;++target) {
        st.bias[target]=inv*sF[target];
        double variance=0;
        for(int l=0;l<G;++l) {
            double cov=inv*(sZF[target][l]-sZ[l]*st.bias[target]);
            variance+=cov*cov;
        }
        if(target==1) {
            for(int i=0;i<G;++i) for(int j=0;j<G;++j)
                variance+=((i==h)+freq[i]*inv)*((j==h)+freq[j]*inv)*remainder[G*i+j];
        }
        st.scale[target]=std::sqrt(std::max(variance,0.));
    }
    return st;
}
}
extern "C" void six_integrate(int n,int b,int m,int threads,const double* trials,const double* star,
        const double* nodes,const double* c,const double* load,const double* remainder,
        const double* se,double* summary) {
    // Two target blocks of 12 columns: bias, IJ scale, successful fractions, 4+4 quantiles.
    #pragma omp parallel for num_threads(threads) schedule(dynamic,4)
    for(int i=0;i<n;++i) {
        const double* x=trials+J*i;
        int h=winner(x,c);
        if(h<0) continue;
        State obs=moments(x,h,c,nodes,m,load,remainder);
        std::array<std::vector<double>,4> roots;
        for(auto &a:roots) a.reserve(b);
        for(int j=0;j<b;++j) {
            const double* d=star+j*J;
            double child[G];for(int l=0;l<G;++l) child[l]=x[l]+d[l];
            int w=winner(child,c);
            if(w<0) continue;
            State st=moments(child,w,c,nodes,m,load,remainder);
            if(!st.usable) continue;
            for(int t=0;t<2;++t) {
                double err=d[t*G+w]-st.bias[t];
                if(st.scale[t]>0) roots[t*2].push_back(err/st.scale[t]);
                roots[t*2+1].push_back(err/se[t*G+w]);
            }
        }
        for(int t=0;t<2;++t) {
            double* dst=summary+(i*2+t)*12;
            dst[0]=obs.bias[t];dst[1]=obs.scale[t];dst[2]=double(obs.usable)/m;
            dst[3]=double(roots[t*2].size())/b;
            for(int mode=0;mode<2;++mode) {
                auto &v=roots[t*2+mode];if(v.empty()) continue;
                std::sort(v.begin(),v.end());
                for(int p=0;p<Q;++p) dst[4+Q*mode+p]=v[std::ceil(probs[p]*v.size())-1];
            }
        }
    }
}
// Numerical identity test with an independently computed conditional moment.
extern "C" void six_moment(const double* x,int h,const double* c,const double* nodes,int m,
          const double* load,const double* remainder,double* dest) {
    auto s=moments(x,h,c,nodes,m,load,remainder);
    dest[0]=s.bias[0];dest[1]=s.bias[1];dest[2]=s.scale[0];dest[3]=s.scale[1];dest[4]=s.usable;
}
