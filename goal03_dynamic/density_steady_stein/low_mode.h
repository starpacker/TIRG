/* Include density_replica/field.c first.  The Table must be for camera A.
   All coefficient arrays are indexed by powers of t=X0, not X0-.824.
   Real arithmetic contract in PROOF.md.  Ordinary double implementation. */
#ifndef TIRG_A_LOW_MODE
#define TIRG_A_LOW_MODE
typedef struct {
    double p,s,j,u,d,e;   /* visible power, total nz power, excess visible rate,
                              B0 constant, int Y Z^2, nonlinear visible scalar */
    double gu,gd,ge;      /* exact linear sensitivities, q-dual norm */
    double kz,z4,yz;      /* ||grad Z||, ||Z^2||, ||YZ|| */
} LowMode;
static void low_mode(const Table *p,const double *z,LowMode *out){
    const Plan *P=&p->P;
    const int *cam=P->cam[0];
    double nz=0.,vis=0.,extra=0.,ak=0.,cu=0.,z4=0.,yz=0.,ep[6]={0};
    Mode zz={0},k={0},pr,jr,er;
    Field a,b,d,f,g;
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
        double sc=.02*x*b[i]-x*x2/6.;
        REP(j,6)ep[j]+=p->ref[j][i]*sc;
        cu+=x*x2;
        d[i]=x2;f[i]=y*x;
        g[i]=.02*(y*b[i]-x*ky)-.5*y*x2;
        z4+=sq(x2);yz+=sq(f[i]);
    }
    proj(P,d,pr);proj(P,f,jr);proj(P,g,er);
    double e=0.,dt=0.,gu=0.,gd=0.,ge=0.;
    for(int i=1;i<n;i++)er[i]+=.02*(P->Q[i]-1.)*jr[i];
    REP(j,6){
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
static void low_radius(const LowMode *v,double r,double *du,double *dd,double *de){
    const double m=.289,vv=.55143,w=.32588;
    double a=sqrt(v->s),b=2.44949*sqrt(v->p);
    *du=r*(v->gu+r*(.02+.5*a*w+r*m*w/6.));
    *dd=r*(v->gd+r*(2.*vv*m*a+b*m*m+r*vv*m*m));
    *de=r*(v->ge+r*(.02*(b+2.*vv*v->kz)+.5*(vv*m*v->z4+w*v->yz)
          +r*(.02*vv+(3.*vv*a+b*m)*w/6.+r*vv*m*w/6.)));
}
static double low_quadmax(double a,double b,double pl,double ph){
    double pm=fmax(pl,fmin(ph,.5*a/b));
    return pm*(a-b*pm);
}
static double low_quadmin(double a,double b,double pl,double ph){
    return fmin(pl*(a-b*pl),ph*(a-b*ph));
}
/* For f=tau*t^8*p^2/16, return coefficient enclosures for (Delta+B.grad)f.
   Require tau>=0, r>=0.  r=0 gives the unshifted coefficients, lo=hi. */
static void low_coeff(const LowMode *v,double r,double tau,double *lo,double *hi){
    double du,dd,de;
    low_radius(v,r,&du,&dd,&de);
    double k=tau/16.,p0=sqrt(v->p),s0=sqrt(v->s),j0=sqrt(v->j);
    double pl=sq(fmax(0.,p0-.289*r)),ph=sq(p0+.289*r);
    double sl=sq(fmax(0.,s0-.289*r)),sh=sq(s0+.289*r);
    double jl=sq(fmax(0.,j0-.86627*r)),jh=sq(j0+.86627*r);
    if(r==0.){
        pl=ph=v->p;sl=sh=v->s;jl=jh=v->j;
    }
    REP(i,6)lo[i]=hi[i]=0.;
    lo[6]=56.*k*sq(pl);hi[6]=56.*k*sq(ph);
    lo[7]=8.*k*(v->u-du)*sq(v->u-du>=0.?pl:ph);
    hi[7]=8.*k*(v->u+du)*sq(v->u+du>=0.?ph:pl);
    lo[8]=k*low_quadmin(32.+4.*(v->e-de-jh),48.+4.*sh,pl,ph);
    hi[8]=k*low_quadmax(32.+4.*(v->e+de-jl),48.+4.*sl,pl,ph);
    lo[9]=-2.*k*(v->d+dd)*(v->d+dd>=0.?ph:pl);
    hi[9]=-2.*k*(v->d-dd)*(v->d-dd>=0.?pl:ph);
    lo[10]=-(10./3.)*k*sq(ph);hi[10]=-(10./3.)*k*sq(pl);
}
#endif
