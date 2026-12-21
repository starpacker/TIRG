#ifndef gc_conditions_included
#define gc_conditions_included
#include <math.h>

/* Scalar gate enclosure. See PROOF.md for conventions and arithmetic assumptions. */
typedef struct { double lo, hi; } gc_pair;
static inline double gc_min(double x,double y){return x<y?x:y;}
static inline double gc_max(double x,double y){return x>y?x:y;}
static inline gc_pair gc_pad(double x,double y){
    double v=1.e-14*(1.+fabs(x)+fabs(y));
    return (gc_pair){x-v,y+v};
}
static inline gc_pair gc_band(double x,double e){return gc_pad(x-e,x+e);}
static inline gc_pair gc_add(gc_pair x,gc_pair y){return gc_pad(x.lo+y.lo,x.hi+y.hi);}
static inline gc_pair gc_sub(gc_pair x,gc_pair y){return gc_pad(x.lo-y.hi,x.hi-y.lo);}
static inline gc_pair gc_scale(gc_pair x,double k){
    return k>=0.?gc_pad(x.lo*k,x.hi*k):gc_pad(x.hi*k,x.lo*k);
}
static inline gc_pair gc_mul(gc_pair x,gc_pair y){
    double a=x.lo*y.lo,b=x.lo*y.hi,c=x.hi*y.lo,d=x.hi*y.hi;
    return gc_pad(gc_min(gc_min(a,b),gc_min(c,d)),gc_max(gc_max(a,b),gc_max(c,d)));
}
static inline gc_pair gc_sq(gc_pair x){
    double a=x.lo*x.lo,b=x.hi*x.hi;
    return gc_pad(x.lo<=0. && x.hi>=0.?0.:gc_min(a,b),gc_max(a,b));
}
static inline gc_pair gc_div(gc_pair x,gc_pair y){
    return gc_mul(x,gc_pad(1./y.hi,1./y.lo));
}
static inline gc_pair gc_root(gc_pair x){
    return gc_pad(sqrt(gc_max(0.,x.lo)),sqrt(gc_max(0.,x.hi)));
}
static inline gc_pair gc_tail(double t){
    return gc_band(.5*erfc(t*.70710678118654752440),1.e-13);
}
static inline gc_pair gc_phi(double t){
    return gc_band(.39894228040143267794*exp(-.5*t*t),1.e-13);
}
static inline double gc_support(double x,double y){
    if(!(x>0.) || !(y>0.))return 0.;
    double a=y/x;
    return gc_max(0.,x*(-expm1(-a))/a-1.e-12*(1.+x));
}
/* Interval lower M1, upper M2 on a chosen half-space. */
static inline double gc_half(const gc_pair *v,double t,double *e){
    gc_pair p=gc_tail(t),phi=gc_phi(t);
    gc_pair t2=gc_band(t*t,0.),t3=gc_scale(t2,t);
    gc_pair L=gc_add(gc_scale(v[3],t),gc_add(
        gc_mul(v[4],gc_sub(t2,(gc_pair){1.,1.})),
        gc_mul(v[5],gc_sub(t3,gc_band(3.*t,0.)))));
    gc_pair K=gc_add(gc_mul(v[3],gc_add(t2,(gc_pair){1.,1.})),gc_add(
        gc_mul(v[4],t3),gc_mul(v[5],gc_sub(gc_sub(gc_sq(t2),gc_scale(t2,2.)),(gc_pair){1.,1.}))));
    gc_pair a=gc_add(gc_mul(p,v[0]),gc_mul(phi,gc_add(v[1],L)));
    *e=gc_max(*e,a.lo);
    if(a.lo<=0.)return 0.;
    gc_pair b=gc_add(gc_mul(p,gc_add(gc_sq(v[0]),gc_sq(v[1]))),gc_sq(v[2]));
    gc_pair c=gc_add(gc_mul(v[0],L),gc_mul(v[1],gc_add(v[0],K)));
    b=gc_add(b,gc_mul(phi,gc_add(gc_scale(c,2.),gc_scale(gc_sq(v[1]),t))));
    return gc_support(a.lo,b.hi);
}
/* Upper E[normal * event] at either sign by fixed normal hinge lines. */
static inline double gc_hinge(double p){
    double v=.398942280402;
    v=gc_min(v,.197796557402+.5*p);
    v=gc_min(v,.083315470589+p);
    v=gc_min(v,.029306793764+1.5*p);
    v=gc_min(v,.008490702618+2.*p);
    v=gc_min(v,.002004137181+2.5*p);
    v=gc_min(v,.000382154319+3.*p);
    return v+1.e-12;
}
/* input: mu4, d0, beta4, c2,c3,c4, muD, a, sd_u, h6. Output: R,S,z-,z+,ell-,ell+,w. */
static int gc_box(const double *input,double *out){
    gc_pair v[10];
    for(int i=0;i<10;++i){
        if(!(fabs(input[i])<=20.))return 0;
        v[i]=gc_band(input[i],1.e-8);
        if(i==1 || i==2 || i>=7){
            if(v[i].hi<0.)return 0;
            v[i].lo=gc_max(0.,v[i].lo);
        }
    }
    double full=gc_add(gc_sq(v[0]),gc_add(gc_sq(v[1]),gc_sq(v[2]))).hi;
    double r=gc_support(v[0].lo,full);
    double e=gc_max(0.,v[6].lo);
    if(v[1].lo>1.e-7){
        double t=gc_min(8.,gc_max(-7.,-input[0]/input[1]));
        double y=t-((t*t-1.)*input[3]+t*(t*t-3.)*input[4]+(t*t*(t*t-6.)+3.)*input[5])/input[1];
        double j=floor(20.*t+.5)/20.;
        const double grid[]={t,y,j,j-.05,j+.05,j-.15,j+.15,j-.35,j+.35};
        for(int i=0;i<9;++i){
            double b=gc_min(8.,gc_max(-8.,grid[i]));
            r=gc_max(r,gc_half(v,b,&e));
        }
    }
    if(!(r>0. && r<1.))return 0;
    e=gc_max(e,r);
    gc_pair mu=v[6],a=v[7],d=v[8];
    gc_pair beta=gc_add(v[2],gc_mul(v[9],gc_band(.70710678118654752440,1.e-15)));
    gc_pair bb=gc_sq(beta),aa=gc_sq(a),var=gc_add(aa,bb);
    gc_pair total=gc_add(gc_sq(mu),var);
    double upper=gc_scale(gc_add(mu,gc_root(total)),.5).hi;
    if(!(upper>=r && upper<1.))return 0;
    double pl=r,ph=1.,lower=-.398942280402;
    if(total.lo>1.e-12){
        if(mu.lo>0.)pl=gc_max(pl,gc_div(gc_sq(mu),total).lo);
        if(mu.hi<0.)ph=gc_min(ph,gc_div(var,total).hi);
    }
    if(a.lo>1.e-6 && aa.lo>0.){
        gc_pair t=gc_div(gc_scale(mu,-1.),a);
        if(t.lo>=-8. && t.hi<=8.){
            gc_pair pc={gc_tail(t.hi).lo,gc_tail(t.lo).hi};
            double dx=gc_add(gc_div(gc_scale(d,.763762616),a),
                             gc_div(gc_scale(bb,.120985363),aa)).hi;
            pl=gc_max(pl,gc_pad(pc.lo-dx,pc.hi+dx).lo);
            ph=gc_min(ph,gc_pad(pc.lo-dx,pc.hi+dx).hi);
            gc_pair rem=gc_div(gc_add(gc_scale(bb,.199471141),gc_mul(beta,d)),aa);
            double f0=gc_min(gc_phi(t.lo).lo,gc_phi(t.hi).lo);
            double corr=gc_mul(t,gc_sub((gc_pair){pl,ph},pc)).lo;
            lower=gc_max(lower,gc_sub(gc_pad(f0+corr,f0+corr),rem).lo);
        }
    }
    if(!(pl<=ph))return 0;
    double p=gc_min(.5,gc_min(ph,gc_pad(1.-pl,1.-pl).hi));
    double hi=gc_hinge(p);
    gc_pair prob={pl,ph};
    double n0=gc_sub((gc_pair){e,e},gc_mul(mu,prob)).lo;
    if(n0>0. && a.lo>1.e-6 && var.lo>1.e-12){
        gc_pair rad=gc_pad(p*(1.-p),p*(1.-p));
        gc_pair diff=gc_sub(gc_mul(var,rad),gc_sq((gc_pair){n0,n0}));
        if(diff.hi<0.)return 0;
        gc_pair num=gc_sub(gc_scale(a,n0),gc_mul(beta,gc_root(diff)));
        lower=gc_max(lower,gc_div(num,var).lo);
    }
    gc_pair z=gc_sub(prob,(gc_pair){r,upper});
    z.lo=gc_max(0.,z.lo); z.hi=gc_min(1.,z.hi);
    gc_pair ell=gc_sub((gc_pair){gc_max(-hi,lower),hi},gc_mul(a,z));
    double dd=d.hi*.5;
    ell=gc_add(ell,(gc_pair){-dd,dd});
    ell.lo=gc_max(-.398942280402,ell.lo);
    ell.hi=gc_min(.398942280402,ell.hi);
    if(!(z.lo<=z.hi && ell.lo<=ell.hi))return 0;
    double y=gc_max(z.lo,gc_min(.5,z.hi));
    gc_pair w2=gc_sub(gc_pad(y*(1.-y),y*(1.-y)),gc_sq(ell));
    if(w2.hi<0.)return 0;
    out[0]=r;out[1]=upper;out[2]=z.lo;out[3]=z.hi;out[4]=ell.lo;out[5]=ell.hi;
    out[6]=gc_min(.5,gc_root(w2).hi);
    return 1;
}
#endif
