/* Include density_replica/field.c first.  Strict IEEE binary64, no fast math.
   z nonzero-mode norm <= 10, |z[0]+.824| <= 7, 0 <= r <= 8.5, tau in [0,.1].
   The center z, tau and r are binary64 inputs.  See PROOF.md for assumptions. */
#ifndef TIRG_A_LOW_GUARD
#define TIRG_A_LOW_GUARD
#include "low_mode.h"
static double low_fast(const Table *p,const double *z,double tau,double *guard){
    const Plan *P=&p->P;
    const int *cam=P->cam[0];
    double nz=0.,vis=0.,extra=0.,ak=0.,cu=0.,dj=0.,ep=0.;
    Mode zz={0},k={0};
    Field a,b;
    for(int i=1;i<n;i++){
        zz[i]=z[i];k[i]=(P->Q[i]-1.)*z[i];
        nz+=sq(z[i]);ak+=k[i]*z[i];
    }
    REP(j,6){
        int i=cam[j];
        vis+=sq(z[i]);extra+=(P->Q[i]-10.)*sq(z[i]);
    }
    synth(P,zz,a);synth(P,k,b);
    ALL(i){
        double y=0.,ky=0.,x=a[i],x2=sq(x);
        REP(j,6){
            double v=p->ref[j][i];
            y+=v*z[cam[j]];ky+=v*k[cam[j]];
        }
        cu+=x*x2;
        dj+=y*x2;
        ep+=y*(.02*x*b[i]-x*x2/6.)-.01*ky*x2;
    }
    double t=z[0]+.824,u=.02*ak-cu/(6.*N),d=dj/N,e=ep/N;
    double pm=sq(vis),ts=sq(t),t6=cub(ts);
    double c6=56.*pm,c7=8.*pm*u,c8=vis*(32.+4.*(e-extra)-(48.+4.*nz)*vis);
    double c9=-2.*vis*d,c10=-(10./3.)*pm;
    double v=(tau/16.)*t6*(c6+t*(c7+t*(c8+t*(c9+t*c10))));
    /* Adaptive absolute enclosure.  Keep the high-order t powers at each state. */
    double aa=nz+1e-10,bb=vis+1e-10,A=sqrt(aa),D=sqrt(bb),T=fabs(t)+1e-10;
    double J=extra+1e-10,U=aa*(2.+2.*A),E=aa*D*(6.+5.*A),H=2.5*aa*D;
    double P0=sq(bb)*(56.+8.*U*T+sq(T)*(48.+4.*aa+(10./3.)*sq(T)))
              +bb*sq(T)*(32.+4.*(E+J)+2.*H*T);
    *guard=1e-24+(tau/16.)*1e-12*P0*quad(T)*T*(.05+12.*T);
    return v;
}
static void low_checked(const LowMode *v,double r,double tau,double *lo,double *hi){
    const double eta=1e-12;
    double a=sqrt(v->s)+1e-9,b=sqrt(v->p)+1e-9;
    LowMode w=*v;
    w.gu+=eta*(30.*a*a+15.*a);
    w.gd+=eta*100.*a*a;
    w.ge+=eta*600.*a*a*(1.+a);
    w.kz+=eta*300.*a;
    w.z4+=eta*100.*a*a;
    w.yz+=eta*100.*a*b;
    double R=r+1e-9,du,dd,de;
    low_radius(&w,R,&du,&dd,&de);
    du=du*(1.+1e-11)+eta*(10.+40.*a)*a*a+1e-21;
    dd=dd*(1.+1e-11)+eta*100.*a*a*b+1e-21;
    de=de*(1.+1e-11)+eta*600.*a*a*b*(1.+a)+1e-21;
    double k=tau/16.,p0=sqrt(v->p),s0=sqrt(v->s),j0=sqrt(v->j);
    double pl=sq(fmax(0.,p0-.289*R)),ph=sq(p0+.289*R);
    double sl=sq(fmax(0.,s0-.289*R)),sh=sq(s0+.289*R);
    double jl=sq(fmax(0.,j0-.86627*R)),jh=sq(j0+.86627*R);
    REP(i,6)lo[i]=hi[i]=0.;
    lo[6]=56.*k*sq(pl);hi[6]=56.*k*sq(ph);
    lo[7]=8.*k*(v->u-du)*sq(v->u-du>=0.?pl:ph);
    hi[7]=8.*k*(v->u+du)*sq(v->u+du>=0.?ph:pl);
    lo[8]=k*low_quadmin(32.+4.*(v->e-de-jh),48.+4.*sh,pl,ph);
    hi[8]=k*low_quadmax(32.+4.*(v->e+de-jl),48.+4.*sl,pl,ph);
    lo[9]=-2.*k*(v->d+dd)*(v->d+dd>=0.?ph:pl);
    hi[9]=-2.*k*(v->d-dd)*(v->d-dd>=0.?pl:ph);
    lo[10]=-(10./3.)*k*sq(ph);hi[10]=-(10./3.)*k*sq(pl);
    double t8=k*ph*(32.+4.*(fabs(v->e)+de+jh)+(48.+4.*sh)*ph);
    for(int i=6;i<=10;i++){
        double m=fmax(fabs(lo[i]),fabs(hi[i]))+(i==8?t8:0.);
        lo[i]-=eta*m+1e-24;
        hi[i]+=eta*m+1e-24;
    }
    lo[6]=fmax(0.,lo[6]);hi[10]=fmin(0.,hi[10]);
}
#endif
