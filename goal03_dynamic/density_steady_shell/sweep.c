#include "../density_zero_isoperimetry/narrow.c"
#include "../density_steady_derivative/support.h"
#include "shell.h"
typedef struct{Fee old;double m,k,rho;} Candidate;
static double around_d(const Env*e,const double*v,const Fee*row,const Quadrature*J,
    const LogPoly*W,const LowMode*U,const JetCurve*jb,const LowMode*B,const Candidate*param){
    double r=row->r+1e-9,total=0.,d[3];
    REP(k,3){
        const double*p=v+k*9;
        d[k]=3e-6+r*(p[6]+r*(p[7]+r*p[8]));
    }
    REP(ix,2){
        const Env*H=e+ix;
        int s=ix?-1:1;
        double c[5];
        Joint M;
        ShellJoint S;
        shell_prepare(B,r,s,(int)param->m,(int)param->k,&S);
        joint_cost(U,r,s,&M);
        log_up(W,r,s,c);
        c[0]-=row->lc;
        double env[CELLS];
        jet_cell(jb,ix,r,CELLS,env);
        REP(j,CELLS){
            double lo=8.*j/CELLS,hi=8.*(j+1)/CELLS,u=H->b[j];
            double a=fmin(env[j],H->a[j]+d[0]+u*(d[1]+u*d[2]));
            double b=quad(a)+row->L*near_log(c,lo,hi)+row->tau*range_fee(&M,lo,hi)+param->rho*shell_fee(&S,lo,hi);
            total+=sq(fmax(b+1.e-5,0.))*H->m[j];
        }
        double bound=powtwo(v)+d[0]+9*(powtwo(v+9)+d[1])+81*(powtwo(v+18)+d[2]);
        double tail=quad(bound)+row->tau*quad(8.)*(sq(8.)*M.ph*(56.+8.*fabs(M.b1))*M.ph
            +quad(8.)*M.ph*(fabs(M.a0)+8.*fabs(M.a1)))/16.;
        tail+=param->rho*shell_tail(&S);
        total+=sq(tail+1.)*J->tail[ix];
    }
    return total*(1+1.e-9)+1.e-23;
}
PUB void debit(const Table* p,const Shift*A,const Quadrature*J,int count,const double*z,int nfees,const Candidate*fees,double*result){
    REP(k,count){
        const double*x=z+123*k;
        double*out=result+k*nfees*3;
        if(!(norm(x)<=9.99&&x[0]==0.)){
            REP(j,3*nfees)out[j]=INFINITY;
            continue;
        }
        LowMode u,Bb;
        LogPoly w;
        double v[81];
        JetCurve d[3];
        low_mode(p,x,&u);shell_mode(p,x,&Bb);logpoly(p,x,&w);shiftrow(A,x,v);
        jet_curve(A,x,p->P.cam[0],v,d);
        REP(i,3){
            Env h[2];
            init(h,v+27*i,1,J);init(h+1,v+27*i,-1,J);
            REP(j,nfees)out[3*j+i]=around_d(h,v+27*i,&fees[j].old,J,&w,&u,d+i,&Bb,fees+j);
        }
    }
}
