// one-dimensional weighted likelihood fits, in the original benchmark's
// log-correlation scale. the input rows are contrasts 4*dot(l1,l2)-1.
#include <algorithm>
#include <cmath>
#include <cstdint>

static double solve(const double* c, const double* w, int m, double low,
                    int& iter, int& flag) {
    iter=0;
    double x=0., g=0., u=0., en=0.;
    int banned=0;
    #pragma omp simd reduction(+:x,g,u,en,banned)
    for (int j=0;j<m;++j) {
        const double z=c[j], p=w[j];
        en += p*z*z;
        x += p*z;
        g += p*z/(1.+low*z);
        u += p*z/(z==-1.?1.:1.+z);
        banned += (z==-1. && p>0.);
    }
    if (en==0.) { flag=3; return low; }
    if (g<=0.) { flag=1; return low; }
    if (!banned && u>=0.) { flag=2; return 1.; }

    flag=0;
    double a=low, b=1.;
    x=std::clamp(x/3.,a,b);
    if (x==1.) x=.5*(a+b);
    for (int k=1;k<=90;++k) {
        iter=k;
        double s=0., info=0.;
        #pragma omp simd reduction(+:s,info)
        for (int j=0;j<m;++j) {
            const double v=c[j]/(1.+x*c[j]);
            s += w[j]*v;
            info += w[j]*v*v;
        }
        if (s==0.) return x;
        if (s>0.) a=x;
        else b=x;
        const double step=s/info;
        if (b-a<=1.e-14) return .5*(a+b);
        const double candidate=x+step;
        if (std::abs(step)<=2.e-15 && candidate>=a && candidate<=b)
            return candidate;
        if (candidate>a && candidate<b && k<36)
            x=candidate;
        else x=.5*(a+b);
    }
    flag=4;
    return x;
}

extern "C" void fit_pairs(const double* c, const double* w, int pairs, int draws,
                          int m, double lower, double* result,
                          int32_t* iters, int32_t* flags) {
    for (int j=0;j<pairs;++j) {
        for (int i=0;i<draws;++i) {
            int it=0, flag=0;
            const int k=i*pairs+j;
            result[k]=solve(c+j*m,w+i*m,m,lower,it,flag);
            iters[k]=it;
            flags[k]=flag;
        }
    }
}
