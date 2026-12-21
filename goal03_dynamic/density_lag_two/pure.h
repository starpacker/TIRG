/* D3 m=7,8. One derivative, b=2,3 fresh legs, and a possible already read V. */
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef struct {byte n,h[7];double unused;} Word;
enum{OFFSET=85000,SIZE=170001};
static int w[123],kin[123],look[SIZE];
static double cov[123];
#define REQUIRE(x) do{if(!(x))return -__LINE__;}while(0)
#include "angles.h"
API int start(const int*coords,const int*K,const double*iv,const double*phi,int r,double*out){
    REQUIRE(r>0&&r<=24);
    memset(look,-1,sizeof(look));
    memcpy(w,coords,sizeof(w));memcpy(kin,K,sizeof(kin));memcpy(cov,iv,sizeof(cov));
    for(int j=0;j<123;j++)look[OFFSET+w[j]]=j;
    return formAngles(phi,r,out);
}
API void finish(void){free(mom0);free(tail3);}
API int process(int n,int V,const Word*src,const double*X){
    double empty[24]={0};
    for(int i=0;i<n;i++){
        const byte*h=src[i].h;
        int m=src[i].n,l=m-1+(V>=0);
        if(l<4)continue;
        REQUIRE(l==4||l==5);
        const double*u=X+(size_t)i*rank0;
        for(int j=0;j<m;j++){
            int x=h[j],k=0,r=0,s=1;
            byte F[5];
            for(int t=0;t<m;t++)if(j!=t){
                k+=kin[h[t]];F[r++]=h[t];s+=h[t]==V;
            }
            if(V>=0){F[r++]=V;k+=kin[V];}
            REQUIRE(k<=45&&r==l);
            double c=(V>=0?cov[V]*s:1.)/cov[x]*(l+1)*(l+2);
            tally(F,l,3,indRight[x],k,c*(l+3)/36.,u,NULL,l-4);
            if(l==5)tally(F,l,2,indRight[x],k,c,empty,u,2);
        }
    }
    return 0;
}
