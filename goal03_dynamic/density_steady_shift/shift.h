#ifndef TIRG_STEADY_SHIFT
#define TIRG_STEADY_SHIFT
#include "../density_steady_exc/jet.h"
typedef struct {
    int len[2],row[4000][6],tab[3000][4];
    double coeff[4000][3],gr[3000][3],white[123],h1[3],t3[3];
} Shift;
static inline void shiftadd(ZJet* a,double c,ZJet u){a->r+=c*u.r;a->i+=c*u.i;}
static double shiftspec(ZJet A[6][6]){
    double t[5];
    REP(k,5){
        double f=0.;REP(a,6)REP(b,6)f+=sq(A[a][b].r)+sq(A[a][b].i);
        t[k]=f;if(k==4)break;
        ZJet U[6][6];
        REP(a,6)REP(b,a+1){
            double x=0.,y=0.;
            REP(j,6){ZJet d=jpair(A[a][j],A[j][b]);x+=d.r;y+=d.i;}
            U[a][b]=(ZJet){x,y};U[b][a]=(ZJet){x,-y};
        }
        memcpy(A,U,sizeof(U));
    }
    double v=sqrt(t[4])+1e-115;
    for(int k=3;k>=0;k--)v=sqrt(v+1e-11*t[k]);
    return sqrt(v)*(1+1e-10)+2e-6;
}
static void shiftrow(const Shift*A,const double*z,double*out){
    double u=0.;for(int i=1;i<123;i++)u+=sq(z[i]);
    if(!(u<=1024.)){REP(i,81)out[i]=INFINITY;return;}
    ZJet y[123];
    const double rt=.7071067811865475244;
    y[0]=(ZJet){1.,0.};
    for(int i=1;i<62;i++){
        y[i]=(ZJet){rt*z[i],-rt*z[i+61]};
        y[i+61]=(ZJet){rt*z[i],rt*z[i+61]};
    }
    ZJet values[3][3][3]={0},D[3][3][3][123]={0};
    REP(i,A->len[0]){
        const int*L=A->row[i];int t=L[0],h0=L[1],n0=L[2],l=L[3],m=L[4],p=L[5];
        ZJet x=jpair(y[l],y[m]),a=jpair(y[m],y[p]),b=jpair(y[l],y[p]),d=jpair(x,y[p]);
        REP(s,3){
            double c=A->coeff[i][s];
            ZJet*e=D[s][h0][t];
            shiftadd(&values[s][h0][t],c,d);
            shiftadd(e+l,c,a);
            if(n0>=2)shiftadd(e+m,c,b);
            if(n0==3)shiftadd(e+p,c,x);
        }
    }
    ZJet H[3][6][6]={0};
    REP(i,A->len[1]){
        const int*j=A->tab[i];
        ZJet x=y[j[2]],b=y[j[3]];b.i=-b.i;
        ZJet t=jpair(x,b);
        REP(s,3)shiftadd(&H[s][j[0]][j[1]],A->gr[i][s],t);
    }
    REP(s,3){
        REP(t,6)REP(i,t+1)H[s][i][t]=(ZJet){H[s][t][i].r,-H[s][t][i].i};
        REP(h0,3){
            double*o=out+27*s+9*h0;
            ZJet G[6][1100];
            REP(t,3){
                o[t]=1.4142135623730950488*values[s][h0][t].r;
                o[t+3]=-1.4142135623730950488*values[s][h0][t].i;
                for(int j=1;j<123;j++){
                    ZJet b=D[s][h0][t][j];b.r*=A->white[j];b.i*=A->white[j];
                    G[t][j-1]=b;
                    G[t+3][(j-1+61)%122]=(ZJet){b.r,-b.i};
                }
            }
            o[6]=jcost(122,G,0);
            o[7]=!h0?shiftspec(H[s]):(h0==1?A->h1[s]+2.e-6:0.);
            o[8]=!h0?A->t3[s]:0.;
        }
    }
}
#endif
