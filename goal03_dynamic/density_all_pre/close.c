/* Contract X_E D.grad :H: directly against every chaos of degree at most 4
   of the frozen Galerkin reference g. Floating diagnostic. */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef struct {B n,h[7];double c;} Word;
static const double *mv,*iv,*theta;
static int ne;
static const B *E;
static const int32_t *start,*vec;
static const B *birth;
static long long cost;
static int failed;
static const int32_t *indices;
#ifdef ONLY_SIXTH
#include "axis6.h"
#define TOP 6
#define ROWS 165966
#elif defined(ONLY_FIFTH)
#define TOP 5
#define ROWS 10745
#else
#define TOP 4
#define ROWS 848
#endif
static long double orbit_total[ROWS];
static double current;
static void combine(B *H,int n,int rem,double x,double *sum){
    if(n>TOP+rem)return;
#if defined(ONLY_FIFTH)||defined(ONLY_SIXTH)
    if(n+rem<TOP||((n+rem-TOP)&1))return;
#endif
    if(!rem){
        if(!n){sum[0]+=x;orbit_total[0]+=(long double)x*current;return;}
        int key=0;
        B V[TOP];
        for(int k=0;k<n;k++){
            int j=k,idx=H[k];
            while(j&&V[j-1]>idx){V[j]=V[j-1];j--;}
            V[j]=idx;
        }
#ifdef ONLY_SIXTH
        int r=axis6(V);
        if(r<0||r>=ROWS)failed=1;
        else orbit_total[r]+=(long double)x*current;
#else
        for(int i=0;i<n-1;i++)key=128*key+V[i]+1;
#ifdef ONLY_FIFTH
        unsigned h=((uint32_t)key*2654435761u)>>12;
        while(indices[2*h]!=key&&indices[2*h])h=(h+1)&1048575;
        int row=indices[2*h+1];
        if(indices[2*h]!=key||row<0||row>=ROWS)failed=1;
        else orbit_total[row]+=(long double)x*current;
#else
        sum[n]+=x*mv[key];
        if(indices){
            int row=indices[key];
            if(row<=0||row>=848)failed=1;
            else orbit_total[row]+=(long double)x*current;
        }
#endif
#endif
        return;
    }
    int a=E[rem-1];
    if(n+2<=TOP+rem){
        H[n]=a;
        combine(H,n+1,rem-1,x,sum);
    }
    for(int i=0;i<n;i++)if(a+H[i]==122){
        B V[10];
        memcpy(V,H,i);
        memcpy(V+i,H+i+1,n-i-1);
        combine(V,n-1,rem-1,x*iv[a],sum);
    }
}
static void branch(const Word *w,int mask,double *sum){
    B H[11],A[4];int r=0,m=0,key=0;
    for(int j=0;j<w->n;j++)if(mask>>j&1)A[m++]=w->h[j];else H[r++]=w->h[j];
    if(m==4){
        for(int k=0;k<3;k++)if(vec[3*A[0]+k]+vec[3*A[1]+k]+vec[3*A[2]+k]+vec[3*A[3]+k])return;
        double a=1.,b=0.;
        for(int j=0;j<4;j++){a*=iv[A[j]];b+=1./iv[A[j]];}
        combine(H,r,ne,-a*b,sum);
        return;
    }
    for(int j=0;j<m;j++)key=128*key+1+A[j];
    int p=start[2*key],end=start[2*key+1];
    if(p==end)return;
    int left=TOP-ne-r,avoid=0;
    for(int j=0;j<ne;j++)for(int h=0;h<r;h++)if(!(avoid>>h&1)&&E[j]+H[h]==122){
        left+=2;avoid|=1<<h;
        break;
    }
    for(;p<end;p++){
        const B *Q=birth+5*p;
        if((int)Q[4]-3>left)break;
        cost++;
        if(r+Q[0]>TOP+ne)continue;
        memcpy(H+r,Q+1,Q[0]);
        combine(H,r+Q[0],ne,theta[p],sum);
    }
}
API long long apply(int rows,int r,const B*e,const double*g,const double*qinv,const int32_t*xyz,
                    const int32_t*tab,const B*states,const double*coeff,const Word*src,double*out,
                    const int32_t*orbit,double*low){
    if(r<0||r>3||sizeof(Word)!=16)return -1;
    ne=r;E=e;mv=g;iv=qinv;vec=xyz;start=tab;birth=states;theta=coeff;
    cost=failed=0;
    indices=orbit;
    memset(orbit_total,0,sizeof(orbit_total));
    long double a[8][5]={{0}};
    for(int i=0;i<rows;i++){
        double t[5]={0};
        int n=src[i].n;
        current=src[i].c;
        if(n<1||n>7)return -2;
        for(int j=1;j<(1<<n);j++){
            int size=0;
            for(int z=j;z;z&=z-1)size++;
            if(size<=4)branch(src+i,j,t);
        }
        for(int j=0;j<5;j++)a[n][j]+=(long double)src[i].c*t[j];
    }
    for(int n=1;n<=7;n++)for(int d=0;d<5;d++)out[5*n+d]=a[n][d];
    for(int n=0;n<ROWS;n++)low[n]=orbit_total[n];
    return failed?-3:cost;
}
