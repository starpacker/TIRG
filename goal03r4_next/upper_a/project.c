/* Support to the hidden-sign and common-density residuals on a pair.
   Positive single static arguments, not Markov trajectories. */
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
/* Concave upper per chord to f(t). Subtract exact max over supports in u. */
static inline double at(double e,double H,double A,double m,double v,double o,double w,double j,double tau,
        double alpha,double D,const double *t,int n,const double *h,int nh){
    const double c=(tau-D)/A, k=c/(1.-m*m), r=tau*alpha/A;
    const double i=o-m*v, y=i+m*e;
    const double d2=(r-k)*sq(e),d1=e*(k*y-r*o);
    const double d0=-c*sq(e-v)-D/A*sq(pos(v-e))-k*sq(y)+r*sq(o);
    double best=-INFINITY;
    /* h sorted by increasing positive saturation u, q_i(u)=h0-h1*u */
    const double rp=A*(1+m),rn=A*(1-m);
    const double wp=hi(w+j,0.),wn=hi(w-j,0.);
    int ip=0,in=nh-1,jt=0;
    /* support h column 2 is right edge. */
    for(double z=-1.;z<1.;){
        double rtp=h[3*ip+2]*rp/H-1.,rtn=in>0?1.-h[3*(in-1)+2]*rn/H:1.;
        if(ip+1<nh&&rtp<=z){ip++;continue;}
        if(in>0&&rtn<=z){in--;continue;}
        if(jt+1<n&&t[4*jt+1]<=z){jt++;continue;}
        const double *tp=t+4*jt;
        double x=lo(lo(ip+1<nh?rtp:1.,rtn),tp[1]);
        const double hp=h[3*ip+1]*H,hn=h[3*in+1]*H;
        const double p=h[3*ip]*rp-wp-hp,q=h[3*in]*rn-wn-hn;
        const double bp=p/hp,bn=-q/hn;
        if(bp>z)x=lo(x,bp);
        if(bn>z)x=lo(x,bn);
        const double up=bp>z?D/(2*rp):0.,un=bn<=z?D/(2*rn):0.;
        const double a=d2+tp[2]-up*sq(hp)-un*sq(hn);
        const double b=d1+up*hp*p-un*hn*q;
        const double d=d0+tp[3]-up*sq(p)-un*sq(q);
        best=hi(best,vertex(a,b,d,z,x));
        z=x;
    }
    return best;
}
/* For e>=T and |t|<=C. */
static inline double inner(double T,double C,double m,double v,double o,
                          double c,double k,double r,double all){
    const double z=fabs(o/v);
    if(!(v>.05&&z<C-.001))return all;
    const double d=sq(z)/(1-.4*sq(z)),fp=2*z*(.007+2*.034*d)/sq(1-.4*sq(z));
    const double H=(f(C)-f(z)-fp*(C-z))/sq(C-z);
    const double h=fabs(T-v)>.01?(T/v-1-log(T/v))/sq(T-v):.5/sq(lo(T,v));
    const double x0=o/v-m,a1=c+k*sq(x0)-r*sq(z)-h,a2=k-r-H/sq(T),off=fabs(k*x0-r*o/v),det=a1*a2-sq(off);
    const double p=fabs(1-1/v)/2,q=fp/(2*T);
    return (a1>.001&&a2>.001&&det>.001)?v-1-log(v)+f(z)+(a2*sq(p)+2*p*q*off+a1*sq(q))/det:all;
}
/* For e>=T and |t|>=C. Discard constraint e>=T after applying curvature. */
static inline double outer(double T,double C,double m,double v,double o,
                          double c,double k,double r,double all){
    if(v<.05)return all;
    const double h=fabs(T-v)>.01?(T/v-1-log(T/v))/sq(T-v):.5/sq(lo(T,v));
    const double f2=f(1)/sq(T),a=c+k*sq(m)-h,d=k-r-f2,b=-k*m,det=a*d-sq(b);
    if(!(a>.001&&d>.001&&det>.001))return all;
    const double p=(1.-1./v)/2,q=f2*o;
    const double X=(d*p-b*q)/det,Y=(a*q-b*p)/det;
    double z=INFINITY;
    for(int s=-1;s<=1;s+=2){
        const double u=pos(C*(X+v)-s*(Y+o));
        z=lo(z,sq(u)*det/(d*sq(C)+2*b*C*s+a));
    }
    return v-1-log(v)+f2*sq(o)+p*X+q*Y-z;
}
API void project(int N,int count,int n,int nh,const double *X,const double *grid,
               const double *par,const double *t,const double *h,double *Z) {
    const double tau=par[0],pen=par[1],g=par[2],D=par[3],T=par[4],C=par[5],alpha=1-1/pen;
    const double d0=tau/pen-D;
    for(int i=0;i<N;i++){
        const double *x=X+7*i;
        const double A=x[1],m=x[2],v=x[3],o=x[4],w=x[5],j=x[6];
        const double c=(tau-D)/A, k=c/(1-m*m),r=tau*alpha/A;
        const double all=1.37+f(1)+fabs(v)+.25*A/d0;
        const double g0=g/(1+alpha*fabs(m));
        double far=-INFINITY;
        for(int s=-1;s<=1;s+=2){
            const double w0=(v+s*o)/(A*(1+s*m)),weight=A*(1+s*m)/2;
            const double gap=weight*d0*sq(pos(g0-.5/d0));
            const double bound=(w0<g0&&g0+w0>0)?lo(all,v-1-log(weight*(g0+w0))+f(1)+.25*A/d0):all;
            far=hi(far,bound-gap);
        }
        const double low=inner(T,C,m,v,o,c,k,r,all),hot=outer(T,C,m,v,o,c,k,r,all);
        double mid=lo(hi(low,hot),inner(T,1,m,v,o,c,k,r,all));
        double best=-INFINITY;
        for(int z=0;z<count;z++){
            const double *cell=grid+6*z,l=cell[0],u=cell[1];
            if(l>=T&&mid<all&&mid<.00055)break;
            if(l>=T&&l>2.5)break;
            const double y1=at(l,u,A,m,v,o,w,j,tau,alpha,D,t,n,h,nh),y2=at(u,u,A,m,v,o,w,j,tau,alpha,D,t,n,h,nh);
            const double guard=.5*tau*sq(u-l)/(A*(1-fabs(m)));
            const double loss=lo(hi(cell[2]+y1,cell[3]+y2),hi(cell[4]+y1,cell[5]+y2))+guard;
            best=hi(best,loss);
        }
        if(mid>=all||mid>=.00055){
            /* Above last endpoint use the linear support. */
            mid=v-1-log(grid[count*6-5])+f(1)+.25*A/d0;
        }
        Z[4*i]=best;Z[4*i+1]=mid;Z[4*i+2]=far;Z[4*i+3]=all;
    }
}
