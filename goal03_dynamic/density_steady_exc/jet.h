#ifndef TIRG_STEADY_EXC_JET
#define TIRG_STEADY_EXC_JET
#include "../density_mh_gate/space.h"
typedef struct {
    int size[4],cam[6],pv[123],conv[8000][4],bin[1100][6],pos[6],dx[3][123],raw[3][123];
    double mass[1100],alpha[6],left[2][6],sig[2][6],linear[2],white[123],grad[2][3][123];
} Jet;
typedef struct {double r,i;} ZJet;
static inline ZJet jpair(ZJet a, ZJet b){ZJet c={a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};return c;}
/* Six signed frequency rows with real structure. Repeated exact Hermitian products. */
static double jcost(int l,ZJet V[6][1100],const double *diag) {
    ZJet A[6][6];
    REP(a,6)REP(b,a+1){
        double x=(a==b&&diag)?diag[a]:0., y=0.;
        REP(j,l){
            x+=V[a][j].r*V[b][j].r+V[a][j].i*V[b][j].i;
            y+=V[a][j].i*V[b][j].r-V[a][j].r*V[b][j].i;
        }
        A[a][b]=(ZJet){x,y};A[b][a]=(ZJet){x,-y};
    }
    double t[5];
    REP(k,5){
        double f=0.;
        REP(a,6)REP(b,6)f+=sq(A[a][b].r)+sq(A[a][b].i);
        t[k]=f;
        if(k==4)break;
        ZJet U[6][6];
        REP(a,6)REP(b,a+1){
            double x=0.,y=0.;
            REP(j,6){
                ZJet d=jpair(A[a][j],A[j][b]);
                x+=d.r;y+=d.i;
            }
            U[a][b]=(ZJet){x,y};U[b][a]=(ZJet){x,-y};
        }
        memcpy(A,U,sizeof(A));
    }
    double upper=sqrt(t[4])+1e-115;
    for(int k=3;k>=0;k--)upper=sqrt(upper+1e-11*t[k]);
    return sqrt(upper)*(1.+1e-10)+2e-6;
}
static void jetrow(const Jet*A,const double *z,double *out) {
    const double r=.70710678118654752440;
    ZJet y[124]={{0}},c[1100]={{0}},v[1100]={{0}},G[6][1100];
    double q=0.;
    MODE(i)q+=sq(z[i]);
    if(!(q<=1024.)){
        REP(i,4)out[i]=INFINITY;
        return;
    }
    y[0].r=z[0];
    for(int i=1;i<62;i++){
        y[i]=(ZJet){r*z[i],-r*z[i+61]};
        y[i+61]=(ZJet){r*z[i],r*z[i+61]};
    }
    REP(i,A->size[0]){
        const int *d=A->conv[i];
        ZJet a=jpair(y[d[0]],y[d[1]]);
        if(d[0]!=d[1]){a.r+=a.r;a.i+=a.i;}
        c[d[2]].r+=a.r;c[d[2]].i+=a.i;
        if(d[3]){v[d[2]].r+=a.r;v[d[2]].i+=a.i;}
    }
    REP(s,2){
        REP(t,3)MODE(i){
            int k=A->dx[t][i],j=A->raw[t][i];
            ZJet b=c[k];
            if(A->pv[i]){b.r-=v[k].r;b.i-=v[k].i;}
            double a=A->grad[s][t][i],u=A->white[i];
            double x=u*(a*y[j].r-.5*b.r+(i==A->cam[t]?A->linear[s]:0.));
            double w=u*(a*y[j].i-.5*b.i);
            G[t][i]=(ZJet){x,w};
            G[t+3][i?(i>61?i-61:i+61):0]=(ZJet){x,-w};
        }
        out[s]=jcost(123,G,0);
    }
    REP(t,6)REP(i,A->size[1]){
        ZJet u=y[A->bin[i][t]];
        G[t][i]=(ZJet){A->mass[i]*u.r,A->mass[i]*u.i};
    }
    REP(s,2){
        REP(t,6)G[t][A->pos[t]].r=A->mass[A->pos[t]]*y[0].r+A->left[s][t];
        out[2+s]=jcost(A->size[1],G,A->sig[s]);
    }
}
#endif
