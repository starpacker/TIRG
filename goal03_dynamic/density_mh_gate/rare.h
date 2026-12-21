#ifndef TIRG_RARE
#define TIRG_RARE
/* x is one static field, not a proposal. No sampling at the MH step.
 * norm bounds rounded outward below. See TAIL.md for the two early exits. */
static inline double fourth(double x){return sqrt(sqrt(x));}
static inline double fourth_noise(double x,double v){return fourth(quad(x)+6.*v*sq(x)+3.*v*v);}
static double variance_fee(double U,double U8,double V,double Z){
    /* half the Poincare bound for the nonconstant part of g_T */
    return .022361*(.0005*(6724.+41.*(11.75+11.10)*U*U+11.75*U*V+
                              (5./12.)*11.10*11.75*quad(U8))
                  +.25*11.75*Z*Z+.5*11.10*.084*U*Z);
}
static double crude(double x,double y,double q,double z){
    /* arguments ||x||4, ||x||2, ||Qx||2, ||Qx||4 */
    const double c=3.331,D=5.21,t=.084;
    double d=h*(q+c*cub(x)/6.), e=h*(z+c*c*cub(x)/6.), s=x+e;
    double P=.4*.022361*(4.*MASS+.5*11.75*x*x);
    double m1=(D*cub(e)+3.*B*4.*d+t*c*(3.*x*(e*e+B)+2.*e*(e*e+3.*B)))/12.;
    double m2=.5*h*h*(MASS*82.*q+6724.*c*cub(x)/6.);
    double m3=h/12.*82.*c*(e*(s*s+s*x+x*x)+3.*B*s+t*cub(x));
    double m4=h/4.*(D*(e*(x+s)*z+B*q+(s*s+B)*82.*c*d)+8.*C*s+t*c*x*x*z);
    double m5=h/24.*(11.75*((s*s+B)*c*(cub(s)+3.*B*s)+c*quad(x)*x+.012*123.*s*(s*s+B))+.000024*4.*7009.*s);
    double gr=variance_fee(fourth_noise(s,B),s+.888,fourth_noise(z+c*82.*d,H_CONST),fourth_noise(e,B));
    return P+.192*y+m1+m2+m3+m4+m5+gr;
}
static double narrow(const Plan *P,const double *x,const double *xf,const double *qx,double x4,double x2){
    /* Mean computed as a vector. Bound the variance without any matrix assembly. */
    Field f,gf,m,qm,t,u,v,k2t,k3m;
    Mode c3,g,mm,qmm,vm,dx,dz,a6;
    ALL(i)f[i]=cub(xf[i]);
    proj(P,f,c3);
    MODE(i){
        g[i]=qx[i]+c3[i]/6.;
        mm[i]=x[i]-h*g[i]; qmm[i]=P->Q[i]*mm[i];
    }
    synth(P,g,gf);synth(P,mm,m);synth(P,qmm,qm);
    double t4=0.,q4=0.,d4=0.,t8=0.;
    ALL(i){
        double b=m[i],a=xf[i],r=b-a;
        t[i]=sq(b)+B;u[i]=cub(b)+3.*B*b;
        double f4=quad(b)+6.*B*b*b+3.*B*B;
        t4+=f4;t8+=sq(quad(b))+28.*B*quad(b)*b*b+210.*B*B*quad(b)+420.*cub(B)*b*b+105.*quad(B);
        q4+=quad(qm[i])+6.*H_CONST*sq(qm[i])+3.*sq(H_CONST);
        d4+=quad(r)+6.*B*r*r+3.*B*B;
        f[i]=(u[i]-3.*b*a*a+2.*cub(a))/12.-h*.25*a*a*gf[i];
    }
    proj(P,f,dx);proj(P,u,vm);synth(P,vm,v);k2apply(P,t,k2t);k3apply(P,mm,k3m);
    ALL(i){
        double b=m[i],a=xf[i];
        f[i]=h*.25*(qm[i]*t[i]+2.*C*b)-(2.*u[i]-3.*a*t[i]+cub(a))/12.
             +h/24.*(t[i]*v[i]+.012*b*k2t[i]+.000024*k3m[i]);
    }
    proj(P,f,dz);
    double mu=0.;
    MODE(i){
        double q=P->Q[i], T=1.-h*(q+MASS);
        double val=(dx[i]-h*.5*q*g[i])+T*(dz[i]+h*.5*q*qmm[i]+h/12.*q*vm[i]);
        double axis=h*.5*q*q*(sq(1.-h*q)-1.);
        mu+=sq(val)/(i?1.+24.*axis*axis:.0625);
    }
    /* K^-1 <= I + 15 e_0 e_0^t. M_{x^2} is PSD. */
    double p2=sq(fmax(MASS,.5*sqrt(123.*x4)-MASS))+15.*fmax(0.,MASS*MASS-MASS*x2+.25*x4);
    return .4*.022361*sqrt(p2)+sqrt(mu)
           +variance_fee(fourth(t4/N),sqrt(fourth(t8/N)),fourth(q4/N),fourth(d4/N));
}
/* A continuous independent mark lives on [0,cap]. A negative return proves
 * the marked event absent; otherwise test the high-dimensional certificate. */
static double marked(const Plan *P,const double *x,double mark){
    Mode qx; Field xf,qf;
    scaleQ(P,x,qx);
    double x2=dot(x,x),q=norm(qx);
    if(!(x2<36. && q<150.))return 99.;
    synth(P,x,xf);
    double x4=0.;ALL(i)x4+=quad(xf[i]);
    x4/=N;
    double wt=exp(.3*x2-x4/24.);
    synth(P,qx,qf);
    double z4=0.;ALL(i)z4+=quad(qf[i]);z4/=N;
    double a=crude(fourth(x4),sqrt(x2),q,fourth(z4));
    if(mark>wt*pow(a+.00001,1.2)+1.e-8)return -1.;
    double b=narrow(P,x,xf,qx,x4,x2);
    if(mark>wt*pow(b+.00001,1.2)+1.e-8)return -2.;
    return b;
}
PUB void thin(const Plan *P,int count,const double *x_modes,const double *marks,double *out){
    REP(i,count)out[i]=marked(P,x_modes+n*i,marks[i]);
}
#endif
