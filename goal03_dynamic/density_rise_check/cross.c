/* Floating comparison of overlap classes, excluding actual high-degree activation. */
#include <stdint.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef long long I;
typedef double R;
typedef struct {R mass,z[4];} Value;
#define SIZE 2197
#define RANGE 73
API int run(int n,int rows,const byte*words,const R*coef,const int*labels,const int*k,
    const R*t,const int*pos,const int*code,const int*lut,const R*J,const byte*groups,
    const byte*first,const R*power,R*out){
    Value y={0};
    for(int row=0;row<rows;row++){
        const byte*h=words+row*n;
        R d=coef[row]*coef[row];int rate=0;
        int m=1;
        for(int i=0;i<n;i++){
            int x=h[i];rate+=k[x];m=(i&&h[i-1]==x)?m+1:1;
            d*=m/(2.974+9*k[x]);
        }
        /* directions whose image of the first slot still appears in h */
        int stab=0;
        for(int g=0;g<48;g++){
            const byte*f=groups+g*123;
            int low=f[h[0]];
            if(low<h[0])return -1;
            int j=0;
            for(;j<n;j++)if(h[j]==low)break;
            if(j==n)continue;
            byte r[8];
            for(int j=0;j<n;j++){
                int l=j,x=f[h[j]];
                while(l&&r[l-1]>x){r[l]=r[l-1];--l;}
                r[l]=x;
            }
            if(!memcmp(r,h,n))stab++;
        }
        if(!stab||48%stab)return -2;
        d*=stab/48.;
        y.mass+=d*(2.974*n+9*rate);
        for(int j=0;j<n;j++){
            int x=h[j],axis=labels[x],r0=rate-k[x];
            const R*kernel=J+(axis*RANGE+r0)*SIZE*2;
            const int*loc=pos+123*x;
            R c1=0,c2=0,c3=0;
            for(int l=0;l<n;l++)if(l!=j){
                int a=h[l];
                R d1=1./t[a];
                c1+=d1*kernel[SIZE/2+loc[a]];
                for(int p=l+1;p<n;p++)if(p!=j){
                    int b=h[p];
                    R d2=d1/t[b];
                    c2+=d2*kernel[SIZE+SIZE/2+loc[a]+loc[b]];
                    int v=code[a]+code[b];
                    for(int q=p+1;q<n;q++)if(q!=j){
                        int c=h[q],u=lut[16384+v+code[c]];
                        if(u>=0)c3+=d2*t[u]/t[c];
                    }
                }
            }
            R mu=d*(2.974+9*k[x])/(6*t[x]);
            y.z[0]+=mu*t[x]*power[(axis*RANGE+r0)*2];
            y.z[1]+=mu*3*c1;
            y.z[2]+=mu*3*c2;
            y.z[3]+=mu*c3*power[(axis*RANGE+r0)*2+1];
        }
    }
    for(int j=0;j<4;j++)out[j]+=y.z[j];
    out[4]+=y.mass;
    return 0;
}
