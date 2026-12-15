/* Independent one-sided enclosure for the 03R.22 main price only.
   Binary64, no contraction / reassociation. Constants are padded.
   For each lower or upper root we also check the corresponding power. */
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <float.h>
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
#if DBL_MANT_DIG != 53 || FLT_RADIX != 2
#error Binary64 required
#endif
typedef union {double d; uint64_t i;} Bits;
static inline double U(double x) {
    if (!isfinite(x)) abort();
    Bits b={.d=x};
    if(x==0) b.i=1;
    else b.i+=x>0?1:-1;
    return b.d;
}
static inline double L(double x) {return -U(-x);}
static inline double min2(double a,double b){return a<b?a:b;}
static inline double max2(double a,double b){return a>b?a:b;}
static inline double plus(double a,double b){return U(a+b);}
static inline double mul(double a,double b){return U(a*b);}
static inline double low(double a,double b){return max2(0,L(a*b));}
static inline double sq(double a){return mul(a,a);}
static inline double sqL(double a){return low(a,a);}
static inline double root(double a){
    if(a==0)return 0;
    double y=U(sqrt(a));
    while(sqL(y)<a)y=U(y);
    return y;
}
static inline double rootL(double a){
    if(a<=0)return 0;
    double y=L(sqrt(a));
    while(sq(y)>a)y=L(y);
    return y;
}
static inline double third(double a){
    if(a==0)return 0;
    double y=U(cbrt(a));
    while(low(sqL(y),y)<a)y=U(y);
    return y;
}
typedef struct {
    double g,H,j3,j4,E,n,R,D,G,Z,X,t,M,T,B,gs,extra;
} Price;
typedef struct {
    double l,r,mc,slope,xs,bs,f[2];
} Angle;
typedef struct {
    double d2,d4,d6,d8;
} Disc;
static const Disc full={1,1,1,1};
static inline double cm(double r){
    double a=min2(U(.469),mul(U(11.1),r));
    const double c[]={.35673,.26422,.19469,.13623,.07592};
    const double d[]={2.026,7.026,17.026,37.026,97.026};
    for(int j=0;j<5;j++)a=min2(a,mul(U(c[j]),plus(1,mul(U(d[j]),r))));
    const double e[]={1.14341,.60772,.33648};
    const double f[]={88.974,93.974,103.974};
    for(int j=0;j<3;j++)a=min2(a,mul(U(e[j]),plus(mul(U(f[j]),r),-1)));
    return a;
}
static Angle sector(const Price *p,double l,double r,int far) {
    double t=p->t;
    Angle a;
    a.l=l;a.r=r;a.mc=cm(r);
    if(!(a.mc>=r))abort();
    a.slope=min2(p->G,plus(p->extra,mul(p->gs,root(r))));
    a.xs=min2(U(.101),mul(U(.412),root(r)));
    a.bs=min2(U(.258),root(r));
    const double drift=plus(U(.04058),-low(l,L(low(L(.04058),L(2.974))-U(.04))));
    const double m=max2(p->M,L(p->T-mul(U(.8),r)));
    const double base=L(p->B-r);
    double y=L(rootL(L(m-base))-mul(t,root(U(.02487))));
    const double loss=mul(t,drift);
    const double d=far?L(L(min2(p->B,0)-r)-mul(6,U(.04058))):L(base-loss);
    a.f[0]=far?d:L(d+sqL(max2(0,y)));
    a.f[1]=L(d-mul(U(.066274),max2(0,plus(1,-low(L(2.974),l)))));
    return a;
}
/* Upper quadratic coefficients, then a tangent for negative curvature.
   The tangent location need not be an accurately rounded stationary point. */
static inline double penalty(double A,double B,double m0,double m1,double c){
    double q=mul(U(.00585856),third(sq(plus(A,mul(B,m1)))));
    double k=mul(q,sq(A)), u=mul(2,mul(q,mul(A,B))),v=plus(mul(q,sq(B)),-c);
    if(v>=0)return plus(k,mul(m1,plus(u,mul(v,m1))));
    double m=min2(m1,max2(m0,u/(-2*v)));
    double t=plus(u,mul(2,mul(v,m)));
    return plus(plus(k,mul(-v,sq(m))),mul(t,t>=0?m1:m0));
}
static inline double discount(double a,double b,double x,double y){
    return max2(0,L(1-plus(mul(a,x),mul(b,y))));
}
static Disc discounts(double a,double b,double l,double r){
    double x=sq(U(U(b-a)/a)),y=sq(U(U(r-l)/l));
    Disc f={discount(.5,0,x,y),discount(2,.125,x,y),
            discount(4.5,.5,x,y),discount(8,2,x,y)};
    return f;
}
/* z=1 on a bounded box. On the ray d>=D, use d=1 and z>=1/D
   in the homogeneous majorant of price/d^8. */
static void enclose(const Price *p,const Angle *s,Disc w,double a,double b,
                    double l,double r,int far,int ray,double z,double out[2]){
    double d=sq(b),e=sqL(a),h=mul(r,d),j=low(l,e),z2=sq(z),z4=sq(z2);
    double gam0=plus(mul(3,mul(z2,h)),mul(6,sq(h)));
    double gam=plus(z4,gam0);
    double noise=plus(mul(gam,p->E),mul(plus(mul(6,z2),mul(24,h)),mul(h,p->n)));
    double pos=mul(U(.05),mul(z4,noise));
    double jet=U(.0000273);
    const double c[]={p->j4,p->j3,p->H,p->g};
    double zj=z;
    for(int i=0;i<4;i++) {
        jet=plus(mul(zj,c[i]),mul(b,jet));
        zj=mul(z,zj);
    }
    pos=plus(pos,mul(mul(z,z2),mul(b,plus(jet,mul(U(.05),mul(gam0,p->R))))));
    double X=plus(mul(z,p->X),mul(s->xs,b));
    pos=plus(pos,sq(sq(sq(X))));
    double A=plus(mul(mul(z,z2),p->D),plus(mul(z2,mul(s->slope,b)),mul(U(.02),mul(z,d))));
    double B=plus(mul(.5,mul(z,p->Z)),U(mul(s->bs,b)/6));
    double m0=low(s->l,e),m1=mul(s->mc,d);
    double neg=low(6,sqL(j));
    if(!far&&!ray)neg=L(neg+L(1+low(3,j)));
    neg=low(L(.05),low(w.d8,neg));
    double em=ray?0:L(w.d2+low(j,L(low(3,w.d4)+low(6,low(j,w.d6)))));
    for(int i=0;i<2;i++){
        double f=s->f[i];
        double u=f>0?-low(L(.05),low(em,low(e,f))):mul(U(.05),mul(gam,mul(d,mul(-f,z2))));
        double y=penalty(A,B,m0,m1,low(neg,L(i?.025:.005)));
        out[i]=plus(pos,plus(u,y));
    }
}
static double cover(const Price *p,double a,double b,double l,double r,int far,
                    int depth,double best,double cutoff){
    Angle s=sector(p,l,r,far);
    double val[2];
    enclose(p,&s,full,a,b,l,r,far,0,1,val);
    double y=min2(val[0],val[1]);
    if(y<=best)return best;
    if(depth<=0){
        if(a>0){
            Disc w=discounts(a,b,l,r);
            double corners[2]={0,0};
            for(int i=0;i<4;i++){
                double x=i&1?a:b,h=i&2?l:r;
                enclose(p,&s,w,x,x,h,h,far,0,1,val);
                for(int j=0;j<2;j++)corners[j]=max2(corners[j],val[j]);
            }
            y=min2(y,min2(corners[0],corners[1]));
        }
        return max2(best,y);
    }
    if((b-a)*r>.56*b*(r-l)){
        double t=(a+b)/2;
        best=cover(p,a,t,l,r,far,depth-1,best,cutoff);
        return best>=cutoff?best:cover(p,t,b,l,r,far,depth-1,best,cutoff);
    }
    double t=(l+r)/2;
    best=cover(p,a,b,l,t,far,depth-1,best,cutoff);
    return best>=cutoff?best:cover(p,a,b,t,r,far,depth-1,best,cutoff);
}
static int closed(const Price *p,double D,int far,const double *cuts){
    double z=U(1/D),v[2];
    for(int i=0;i<6;i++){
        double l=cuts[i];
        for(int j=1;j<=5;j++){
            double r=j==5?cuts[i+1]:cuts[i]+(cuts[i+1]-cuts[i])*j/5;
            Angle m=sector(p,l,r,far);
            enclose(p,&m,full,1,1,l,r,far,1,z,v);
            if(min2(v[0],v[1])>0)return 0;
            l=r;
        }
    }
    return 1;
}
static double upper(const Price *p,int far,int depth,double cutoff){
    const double cuts[]={1./84,.022,.04,.071,.125,.21,.337};
    double a=0,b=far?10:.08,best=0;
    for(;b<=1e6;a=b,b*=1.8){
        for(int i=0;i<6;i++){
            best=cover(p,a,b,cuts[i],cuts[i+1],far,depth,best,cutoff);
            if(best>=cutoff)return cutoff;
        }
        if(b>=6&&closed(p,b,far,cuts))return best;
    }
    return cutoff;
}
EXPORT void guard(const double *in,int n,int far,int dep,double cutoff,double *out){
    for(int i=0;i<n;i++,in+=17){
        for(int j=0;j<17;j++)if(!isfinite(in[j])||(in[j]<0&&(j<12||j>14)))abort();
        Price p={in[0],in[1],in[2],in[3],in[4],in[5],in[6],in[7],in[8],in[9],
                 in[10],in[11],in[12],in[13],in[14],in[15],in[16]};
        out[i]=upper(&p,far,dep,cutoff);
    }
}
