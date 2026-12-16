#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
/* Uncorrected real products. The dummy coordinate 123 is exactly 1. */
typedef struct{double re,im;} C;
API void polys(int n,const C* all,const int* cut,const int* pairs,int d,double* val){
    for(int i=0;i<n;i++){
        const C* x=all+i*124;
        double r[124*124],s[124*124];
        for(int a=0;a<124;a++) for(int b=a;b<124;b++){
            r[124*a+b]=x[a].re*x[b].re-x[a].im*x[b].im;
            s[124*a+b]=x[a].im*x[b].re+x[a].re*x[b].im;
        }
        for(int j=0;j<d;j++){
            double v=0.;
            for(int k=cut[j];k<cut[j+1];k++){
                int a=pairs[2*k],b=pairs[2*k+1];
                v+=r[a]*r[b]-s[a]*s[b];
            }
            val[i*d+j]=v/(cut[j+1]-cut[j]);
        }
    }
}
