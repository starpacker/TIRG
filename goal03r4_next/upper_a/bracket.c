/* Two-branch state residual. Design file. */
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
static inline double hi(double a,double b){return a>b?a:b;}
static inline double lo(double a,double b){return a<b?a:b;}
static inline double sq(double x){return x*x;}
static inline double pos(double x){return hi(x,0);}
static inline double f(double x){double d=sq(x)/(1-.4*sq(x));return (.007+.034*d)*d;}
static inline double vertex(double a,double b,double c,double l,double r){
    if(l>r)return -INFINITY;
    if(a<0&&b>=-l*a&&b<=-r*a)return c-b*b/a;
    return c+hi(l*(2*b+l*a),r*(2*b+r*a));
}
static inline double chord(double a,double b,double c,double l,double r,const double *t,int n){
    double best=-INFINITY;
    for(int i=0;i<n;i++,t+=4){
        best=hi(best,vertex(a+t[2],b,c+t[3],hi(l,t[0]),lo(r,t[1])));
    }
    return best;
}
static inline double at(double e,double A,double m,double v,double o,double w,double j,double tau,
                        double alpha,double D,double eta,double B,const double *t,int n){
    const double a=D/(B*B), M=2*sqrt(B*eta);
    const double c=(tau-D)/A, k=c/(1.-m*m), r=tau*alpha/A;
    const double i=o-m*v, y=i+m*e;
    const double d2=(r-k)*sq(e),d1=e*(k*y-r*o);
    const double d0=-c*sq(e-v)-D/A*sq(pos(v-e))-k*sq(y)+r*sq(o);
    const double L=M*A*(1+m)-B*(w+j)-e,R=M*A*(1-m)-B*(w-j)-e;
    const double u=e>0?lo(1.,hi(-1.,L/e)):(L>0?1.:-1.);
    const double v0=e>0?lo(1.,hi(-1.,-R/e)):(R>0?-1.:1.);
    const double sl=.5*a/(A*(1+m)),sr=.5*a/(A*(1-m));
    double best=chord(d2-sl*sq(e),d1+sl*L*e,d0-sl*sq(L),-1,lo(u,v0),t,n);
    best=hi(best,chord(d2-sr*sq(e),d1-sr*R*e,d0-sr*sq(R),hi(u,v0),1,t,n));
    if(u>v0)best=hi(best,chord(d2-(sl+sr)*sq(e),d1+e*(sl*L-sr*R),d0-sl*sq(L)-sr*sq(R),v0,u,t,n));
    else best=hi(best,chord(d2,d1,d0,u,v0,t,n));
    return best;
}
API void bracket(int N,int count,int n,const double *X,const double *grid,
               const double *par,const double *t,double *Z) {
    const double tau=par[0], pen=par[1], g=par[2], D=par[3],eta=par[4],b=par[5],T=par[6];
    const double alpha=1-1/pen;
    for(int i=0;i<N;i++){
        const double *x=X+7*i;
        const double A=x[1],m=x[2],v=x[3],o=x[4],w=x[5],j=x[6];
        double best=-INFINITY;
        for(int z=0;z<count;z++){
            const double *cell=grid+6*z,l=cell[0],r=cell[1];
            const double B=hi(b,sq((l+r)/(2*A))/eta);
            const double y1=at(l,A,m,v,o,w,j,tau,alpha,D,eta,B,t,n),y2=at(r,A,m,v,o,w,j,tau,alpha,D,eta,B,t,n);
            const double guard=.5*(tau+D/sq(B))*sq(r-l)/(A*(1-fabs(m)));
            const double C=lo(hi(cell[2]+y1,cell[3]+y2),hi(cell[4]+y1,cell[5]+y2))+guard;
            best=hi(best,C);
        }
        const double c=(tau-D)/A, k=c/(1-m*m),r=tau*alpha/A;
        const double z=fabs(o/v),d=sq(z)/(1-.4*sq(z)),fp=2*z*(.007+2*.034*d)/sq(1-.4*sq(z)),H=(f(1)-f(z)-fp*(1-z))/sq(1-z);
        const double h=fabs(T-v)>.01?(T/v-1-log(T/v))/sq(T-v):.5/sq(lo(T,v));
        const double x0=o/v-m,a1=c+k*sq(x0)-r*sq(z)-h,a2=k-r-H/sq(T),off=fabs(k*x0-r*o/v),det=a1*a2-sq(off);
        const double p=fabs(1-1/v)/2,q=fp/(2*T),all=1.37+f(1)+fabs(v)+.25*A/(tau/pen-D);
        double mid=(v>.01&&z<.99&&a1>.0001&&a2>.0001&&det>.0001)?v-1-log(v)+f(z)+(a2*sq(p)+2*p*q*off+a1*sq(q))/det:all;
        const double g0=g/(1+alpha*fabs(m)),d0=tau/pen-D;
        double far=-INFINITY;
        /* Negative x implies corresponding w>g0. Otherwise e >= sided lower bound. */
        for(int s=-1;s<=1;s+=2){
            const double w0=(v+s*o)/(A*(1+s*m)),weight=A*(1+s*m)/2;
            const double gap=weight*d0*sq(pos(g0-.5/d0));
            const double bound=(w0<g0&&g0+w0>0)?lo(all,v-1-log(weight*(g0+w0))+f(1)+.25*A/d0):all;
            far=hi(far,bound-gap);
        }
        Z[4*i]=best;Z[4*i+1]=mid;Z[4*i+2]=far;Z[4*i+3]=all;
    }
}
