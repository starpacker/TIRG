/* Include ../density_replica/field.c before this header. Camera A only.
   Mode loops retain just slots 0,3. See PROOF.md for input contract. */
#ifndef TIRG_A_SHELL_GUARD
#define TIRG_A_SHELL_GUARD
#include "../density_steady_stein/low_guard.h"
static void shell_mode(const Table *p,const double *z,LowMode *out){
    const Plan *P=&p->P;
    const int *cam=P->cam[0];
    double nz=0.,vis=0.,extra=0.,ak=0.,cu=0.,z4=0.,yz=0.,ep[6]={0};
    Mode zz={0},k={0},pr,jr,er;
    Field a,b,d,f,g;
    for(int i=1;i<n;i++){
        zz[i]=z[i];k[i]=(P->Q[i]-1.)*z[i];
        nz+=sq(z[i]);ak+=k[i]*z[i];
    }
    for(int j=0;j<6;j+=3){
        int i=cam[j];
        vis+=sq(z[i]);extra+=(P->Q[i]-10.)*sq(z[i]);
    }
    synth(P,zz,a);synth(P,k,b);
    ALL(i){
        double y=0.,ky=0.,x=a[i],x2=sq(x);
        for(int j=0;j<6;j+=3){
            double v=p->ref[j][i];
            y+=v*z[cam[j]];ky+=v*k[cam[j]];
        }
        double sc=.02*x*b[i]-x*x2/6.;
        for(int j=0;j<6;j+=3)ep[j]+=p->ref[j][i]*sc;
        cu+=x*x2;
        d[i]=x2;f[i]=y*x;
        g[i]=.02*(y*b[i]-x*ky)-.5*y*x2;
        z4+=sq(x2);yz+=sq(f[i]);
    }
    proj(P,d,pr);proj(P,f,jr);proj(P,g,er);
    double e=0.,dt=0.,gu=0.,gd=0.,ge=0.;
    for(int i=1;i<n;i++)er[i]+=.02*(P->Q[i]-1.)*jr[i];
    for(int j=0;j<6;j+=3){
        int i=cam[j];
        dt+=z[i]*pr[i];
        double h0=ep[j]/N-.01*(P->Q[i]-1.)*pr[i];
        e+=z[i]*h0;
        er[i]+=h0;
        jr[i]+=.5*pr[i];
    }
    for(int i=1;i<n;i++){
        double q=P->Q[i]+1.974;
        gu+=sq(.04*k[i]-.5*pr[i])/q;
        gd+=4.*sq(jr[i])/q;
        ge+=sq(er[i])/q;
    }
    *out=(LowMode){vis,nz,extra,.02*ak-cu/(6.*N),dt,e,
                   sqrt(gu),sqrt(gd),sqrt(ge),sqrt(ak),sqrt(z4/N),sqrt(yz/N)};
}
/* For a whitened displacement of norm <=r over the 122 nonzero real modes,
   bound |Delta u|, |Delta d|, |Delta e|. */
static void shell_radius(const LowMode *v,double r,double *du,double *dd,double *de){
    const double m=.289,vv=.4087,w=.32588;
    double a=sqrt(v->s),b=1.414214*sqrt(v->p);
    *du=r*(v->gu+r*(.02+.5*a*w+r*m*w/6.));
    *dd=r*(v->gd+r*(2.*vv*m*a+b*m*m+r*vv*m*m));
    *de=r*(v->ge+r*(.02*(b+2.*vv*v->kz)+.5*(vv*m*v->z4+w*v->yz)
          +r*(.02*vv+(3.*vv*a+b*m)*w/6.+r*vv*m*w/6.)));
}

static inline double shell_power(double x,int k){
    return k==1?x:(k==2?sq(x):(k==3?cub(x):quad(x)));
}
static double shell_fast(const Table *p,const double *z,int m,int kpow,double tau,double *guard){
    const Plan *P=&p->P;
    const int *cam=P->cam[0];
    double nz=0.,vis=0.,extra=0.,ak=0.,cu=0.,dj=0.,ep=0.;
    Mode zz={0},k={0};
    Field a,b;
    for(int i=1;i<n;i++){
        zz[i]=z[i];k[i]=(P->Q[i]-1.)*z[i];
        nz+=sq(z[i]);ak+=k[i]*z[i];
    }
    for(int j=0;j<6;j+=3){
        int i=cam[j];
        vis+=sq(z[i]);extra+=(P->Q[i]-10.)*sq(z[i]);
    }
    synth(P,zz,a);synth(P,k,b);
    ALL(i){
        double y=0.,ky=0.,x=a[i],x2=sq(x);
        for(int j=0;j<6;j+=3){
            double v=p->ref[j][i];
            y+=v*z[cam[j]];ky+=v*k[cam[j]];
        }
        cu+=x*x2;
        dj+=y*x2;
        ep+=y*(.02*x*b[i]-x*x2/6.)-.01*ky*x2;
    }
    double t=z[0]+.824,u=.02*ak-cu/(6.*N),d=dj/N,e=ep/N;

    double pm=shell_power(vis,kpow-1),ts=sq(t),tm=shell_power(ts,m/2-1),K=kpow;
    double scale=(tau/16.)*pm*tm;
    double c0=(m*(m-1))*vis,c1=m*vis*u;
    double c2=4.*K*K+2.*K*e-(20.*K+m*(1.+.5*nz))*vis;
    double c3=-K*d,c4=-(m/6.+K)*vis;
    double val=scale*(c0+t*(c1+t*(c2+t*(c3+t*c4))));
    double aa=nz+1e-10,bb=vis+1e-10,A=sqrt(aa),D=sqrt(bb),T=fabs(t)+1e-10;
    double U=aa*(2.+2.*A),E=aa*D*(6.+5.*A),H=2.5*aa*D;
    double P0=bb*(m*(m-1)+m*U*T+sq(T)*(20.*K+m*(1.+.5*aa)+(m/6.+K)*sq(T)))
                       +sq(T)*(4.*K*K+2.*K*E+K*H*T);
    *guard=1e-24+(tau/16.)*1e-12*P0*shell_power(bb,kpow-1)
           *shell_power(sq(T),m/2-1)/T*(.05+12.*T);
    return val;
}
static void shell_errors(const LowMode *v,double r,double *du,double *dd,double *de){
    const double eta=1e-12;
    double a=sqrt(v->s)+1e-9,b=sqrt(v->p)+1e-9;
    LowMode w=*v;
    w.gu+=eta*(30.*a*a+15.*a);
    w.gd+=eta*100.*a*a;
    w.ge+=eta*600.*a*a*(1.+a);
    w.kz+=eta*300.*a;
    w.z4+=eta*100.*a*a;
    w.yz+=eta*100.*a*b;
    double R=r+1e-9;
    shell_radius(&w,R,du,dd,de);
    *du=*du*(1.+1e-11)+eta*(10.+40.*a)*a*a+1e-21;
    *dd=*dd*(1.+1e-11)+eta*100.*a*a*b+1e-21;
    *de=*de*(1.+1e-11)+eta*600.*a*a*b*(1.+a)+1e-21;

}
/* a p^(k-1) - b p^k, maximum over pl..ph. Also allows b<=0. */
static inline double shell_max(double a,double b,int k,double pl,double ph){
    double m=fmax(shell_power(pl,k-1)*(a-b*pl),shell_power(ph,k-1)*(a-b*ph));
    if(b<=0.||a<=0.)return m;
    double p=fmin(ph,fmax(pl,(k-1)*a/(k*b)));
    return fmax(m,shell_power(p,k-1)*(a-b*p));
}
static void shell_checked(const LowMode *v,double r,int m,int k,double tau,double *lo,double *hi){
    double du,dd,de,R=r+1e-9,sc=tau/16.;
    shell_errors(v,r,&du,&dd,&de);
    double pl=sq(fmax(0.,sqrt(v->p)-.289*R)),ph=sq(sqrt(v->p)+.289*R);
    double sl=sq(fmax(0.,sqrt(v->s)-.289*R)),sh=sq(sqrt(v->s)+.289*R);
    double l=shell_power(pl,k-1),h=shell_power(ph,k-1);
    double al=4.*k*k+2.*k*(v->e-de),ah=4.*k*k+2.*k*(v->e+de);
    double bl=20.*k+m*(1.+.5*sl),bh=20.*k+m*(1.+.5*sh);
    double ul=m*(v->u-du),uh=m*(v->u+du),dl=-k*(v->d+dd),dh=-k*(v->d-dd);
    REP(i,11)lo[i]=hi[i]=0.;
    lo[m-2]=m*(m-1)*pl*l;hi[m-2]=m*(m-1)*ph*h;
    lo[m-1]=ul*(ul>=0.?pl*l:ph*h);hi[m-1]=uh*(uh>=0.?ph*h:pl*l);
    lo[m]=fmin(l*(al-bh*pl),h*(al-bh*ph));hi[m]=shell_max(ah,bl,k,pl,ph);
    lo[m+1]=dl*(dl>=0.?l:h);hi[m+1]=dh*(dh>=0.?h:l);
    lo[m+2]=-(m/6.+k)*h*ph;hi[m+2]=-(m/6.+k)*l*pl;
    double abs=h*(4.*k*k+2.*k*(fabs(v->e)+de)+bh*ph);
    for(int i=m-2;i<=m+2;i++){
        double pad=1e-24+1e-12*sc*(fabs(lo[i])+fabs(hi[i])+(i==m?abs:0.));
        lo[i]=sc*lo[i]-pad;hi[i]=sc*hi[i]+pad;
    }
    lo[m-2]=fmax(0.,lo[m-2]);hi[m+2]=fmin(0.,hi[m+2]);
}
/* Pointwise upper for t=sign*x, 0<=lo<=x<=hi<=8.  Multiply by tau
   externally.  The tail dominates the same function divided by (x/8)^10
   on x>=8. The caller must include final sum/product rounding. */
typedef struct {
    double pl,ph,a0,a1,b0,b1,b2,b4;
    int m,k;
} ShellJoint;
static void shell_prepare(const LowMode*v,double r,int sign,int m,int k,ShellJoint*o){
    double du,dd,de,R=r+1e-9;
    shell_errors(v,r,&du,&dd,&de);
    o->m=m;o->k=k;
    o->pl=sq(fmax(0.,sqrt(v->p)-.289*R));
    o->ph=sq(sqrt(v->p)+.289*R);
    double sl=sq(fmax(0.,sqrt(v->s)-.289*R));
    o->a0=4.*k*k+2.*k*(v->e+de)+1e-11*(k*k+k*(fabs(v->e)+de));
    o->a1=k*(dd-sign*v->d)+1e-11*(1.+k*(fabs(v->d)+dd));
    o->b0=m*(m-1);
    o->b1=m*(sign*v->u+du)+1e-11*(1.+m*(fabs(v->u)+du));
    o->b2=-(20.*k+m*(1.+.5*sl))*(1.-1e-11);
    o->b4=-(m/6.+k)*(1.-1e-11);
}
static inline double shell_fee(const ShellJoint*j,double lo,double hi){
    double q=j->a0+j->a1*(j->a1>0.?hi:lo);
    double a=q*(q>0.?sq(hi):sq(lo));
    double b=j->b0+j->b1*(j->b1>0.?hi:lo)+j->b2*sq(lo)+j->b4*quad(lo);
    double x=shell_max(a,-b,j->k,j->pl,j->ph);
    double mag=shell_power(j->ph,j->k-1)*
         ((fabs(j->a0)+fabs(j->a1)*hi)*sq(hi)
            +j->ph*(j->b0+fabs(j->b1)*hi-j->b2*sq(lo)-j->b4*quad(lo)));
    double u=shell_power(sq(hi),j->m/2-1);
    return ((x>=0.?u:shell_power(sq(lo),j->m/2-1))*x+1e-11*(1.+mag*u))/16.;
}
static inline double shell_tail(const ShellJoint*j){
    double val=shell_power(64.,j->m/2-1)*shell_power(j->ph,j->k-1)*
       (64.*(fabs(j->a0)+8.*fabs(j->a1))+j->ph*(j->b0+8.*fabs(j->b1)));
    return (val+1e-11*(1.+val))/16.;
}
#endif
