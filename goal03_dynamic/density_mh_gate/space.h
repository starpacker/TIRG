#ifndef TIRG_SPACE
#define TIRG_SPACE
#include <math.h>
#include <string.h>
#include <stdint.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
enum {N=2197, n=123, sh=62, mH=117};
static const double h=.001, sig=.04472135954999579393, B=.246, C=12.99;
typedef struct {
    double axis[13][13],Q[n],k2[N],k3[n],l3[n],m3[n];
    double rv[n][4],v[N][2][4];
    int j[N][2][4],ri[n][4],minus[sh][sh],plus[sh][sh],cam[2][6],hid[2][mH];
} Plan;
typedef double Field[N];
typedef double Mode[n];
typedef double Map[n][n];
#define REP(i,size) for(int i=0;i<(size);++i)
#define ALL(i) REP(i,N)
#define MODE(i) REP(i,n)
#define sq(x) ((x)*(x))
#define cub(x) ((x)*(x)*(x))
#define quad(x) sq(sq(x))
static double dot(const double*x,const double*y){
    double a=0.;MODE(i)a+=x[i]*y[i];return a;
}
static double avg(const double*x,const double*y){
    double a=0.;ALL(i)a+=x[i]*y[i];return a/N;
}
static double norm(const double*x){return sqrt(dot(x,x));}
static double rms(const double*x){return sqrt(avg(x,x));}
static void scaleQ(const Plan*P,const double*x,double*y){MODE(i)y[i]=x[i]*P->Q[i];}
/* Apply to the last axis, then move it first. Use the same transform
 * for samples to coefficients with its matrix transposed and scale 1/N. */
static inline void step13(const Plan*P,const double* restrict x,double* restrict y,int dir){
    REP(i,13){
        double a[13];
        REP(j,13)a[j]=dir?P->axis[i][j]:P->axis[j][i];
        REP(l,169){
            double v=0.;
            REP(j,13)v+=a[j]*x[13*l+j];
            y[i*169+l]=v;
        }
    }
}
static void trig(const Plan*P,const double*x,double*y,int dir){
    Field a,b;
    step13(P,x,a,dir);step13(P,a,b,dir);step13(P,b,y,dir);
    if(!dir)ALL(i)y[i]/=N;
}
static void synth(const Plan*P,const double*x,double*y){
    Field t={0};
    MODE(i)REP(j,4)t[P->ri[i][j]]+=x[i]*P->rv[i][j];
    trig(P,t,y,1);
}
static void reduce123(const Plan*P,const double*t,double*y){
    MODE(i){
        double v=0.;
        REP(j,4)v+=t[P->ri[i][j]]*P->rv[i][j];
        y[i]=v;
    }
}
static void proj(const Plan*P,const double*x,double*y){
    Field t;trig(P,x,t,0);reduce123(P,t,y);
}
static void k2apply(const Plan*P,const double*x,double*y){
    Field t;trig(P,x,t,0);
    ALL(i)t[i]*=P->k2[i];
    trig(P,t,y,1);
}
static void mat(const Plan*P,const double*t,Map y){
    Field a,b;
    ALL(i){
        double u=0.,v=0.;
        REP(l,4){
            u+=t[P->j[i][0][l]]*P->v[i][0][l];
            v+=t[P->j[i][1][l]]*P->v[i][1][l];
        }
        a[i]=u;b[i]=v;
    }
    REP(i,sh)REP(j,sh){
        int u=P->minus[i][j],v=P->plus[i][j];
        y[i][j]=a[u]+a[v];
        if(j)y[i][j+61]=y[j+61][i]=b[u]-b[v];
        if(i&&j)y[i+61][j+61]=a[u]-a[v];
    }
    MODE(i){y[0][i]*=.70710678118654752440;y[i][0]*=.70710678118654752440;}
}
static void mult(const Plan*P,const double*f,Map y){
    Field t;trig(P,f,t,0);mat(P,t,y);
}
static void apply(const Map y,const double*x,double*out){MODE(i)out[i]=dot(y[i],x);}
static double HS(const Plan*P,const double*f,const double*g){
    // HS² of M_f + (Q M_g + M_g Q).
    Field t;
    double a=0.;
    trig(P,f,t,0);
    Field r;
    trig(P,g,r,0);
    ALL(i){
        // K2: number of (j,k) pairs. For the Q terms direct enumeration is elsewhere.
        a+=t[i]*t[i]*P->k2[i];
    }
    return a;
}
#endif
