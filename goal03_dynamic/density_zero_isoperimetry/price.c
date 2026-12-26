#include "../density_replica/field.c"
#include "../density_steady_shift/shift.h"
#include "../density_steady_stein/low_guard.h"
#include "../density_steady_log/logpoly.h"
#include "basis.h"
typedef struct {double L,lc,tau,r;} Fee;
static double powtwo(const double* x){
    double t=0.;
    REP(j,6)t+=sq(x[j]);
    return sqrt(t);
}
static void pol(const double* v,double r,int sign,double*poly){
    // v[0:3] gives 6-vectors and white perturbations as powers of (t-.824).
    double w[3][6],a[3],b0[3],b[3];
    REP(i,6){
        w[0][i]=v[i]-.824*v[9+i]+sq(.824)*v[18+i];
        w[1][i]=sign*(v[9+i]-1.648*v[18+i]);
        w[2][i]=v[18+i];
    }
    REP(k,3){
        const double *p=v+9*k;
        a[k]=powtwo(w[k])+1e-8;
        b0[k]=3e-6+r*(p[6]+r*(p[7]+r*p[8]));
    }
    b[0]=b0[0]+.824*b0[1]+sq(.824)*b0[2];
    b[1]=b0[1]+1.648*b0[2];
    b[2]=b0[2];
    double c[5]={0},abs[5]={0};
    REP(i,3)REP(j,3){
        double u=0.;
        REP(k,6)u+=w[i][k]*w[j][k];
        abs[i+j]+=(a[i]+b[i])*(a[j]+b[j]);
        c[i+j]+=u+b[i]*(2.*a[j]+b[j]);
    }
    REP(i,5)c[i]+=(1.+abs[i])*1e-10;
    REP(i,5)REP(j,5)poly[i+j]+=c[i]*c[j]+1e-10*(1.+abs[i])*(1.+abs[j]);
}
static double upper(const double*v,const Fee*row,const Quadrature*J,const LogPoly*W,const LowMode*U){
    double lo[11],hi[11],e=0.;
    const double r=row->r+1e-9;
    low_checked(U,r,row->tau,lo,hi);
    for(int s=-1;s<=1;s+=2){
        double lp[5],c[11]={0};
        log_up(W,r,s,lp);
        pol(v,r,s,c);
        REP(i,11){
            const double z=(s<0&&i%2)?-lo[i]:hi[i];
            const double d=i<5?row->L*(lp[i]-(i==0?row->lc:0.)):0.;
            const double t=c[i]+d+z;
            c[i]=t+(fabs(c[i])+fabs(d)+fabs(z)+1.)*1e-11;
        }
        e+=integrate(J,s,c);
    }
    return (1.+1e-10)*e;
}
PUB void cost(const Table* p,const Shift*A,const Quadrature*J,int count,const double*z,int nfees,const Fee*fees,double*result){
    REP(k,count){
        const double*x=z+123*k;
        double*out=result+k*nfees*3;
        if(!(norm(x)<=9.99&&x[0]==0.)){
            REP(j,3*nfees)out[j]=INFINITY;
            continue;
        }
        LowMode u;
        LogPoly w;
        double v[81];
        low_mode(p,x,&u);logpoly(p,x,&w);shiftrow(A,x,v);
        REP(j,nfees)REP(i,3)out[3*j+i]=upper(v+27*i,fees+j,J,&w,&u);
    }
}
