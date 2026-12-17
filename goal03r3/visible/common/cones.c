/* One-sided upper on each cell. Scalar fields only, no transition samples. */
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
static inline double high(double a,double b){return a>b?a:b;}
static inline double low(double a,double b){return a<b?a:b;}
static inline double sq(double x){return x*x;}
static inline double pos(double x){return high(x,0.);}
static inline double loss(double r,double f,double f0,double h,double y){
    const double q=h*r*r-f, p=h*r*y;
    const double t=(q>p)?p/q:1.;
    return f0+f*sq(t)-h*sq(pos(r*t-y));
}
API void cones(const int n,const int count,const double *X,const double *grid,
               const double *par,double *Z) {
    const double a=par[0], b=par[1], tau=par[2], g=par[3];
    const double f0=par[4],f1=par[5],f2=par[6];
    for(int i=0;i<n;i++){
        const double *x=X+7*i;
        const double A=x[1],m=x[2],v=x[3],o=x[4],w=x[5],u=x[6];
        const double r0=g*A-b*w;
        const double c=(tau-a*sq(b))/(A*(1.-m*m));
        const double d0=.5*a/(A*(1.+fabs(m)));
        const double j=o-m*v, k=-b*(u-m*w);
        double best=-INFINITY;
        for(int t=0;t<count;t++){
            const double *cell=grid+6*t;
            const double l=cell[0],r=cell[1];
            const double pl=(tau*sq(pos(v-l))+a*sq(pos(r0-l)))/A;
            const double pr=(tau*sq(pos(v-r))+a*sq(pos(r0-r)))/A;
            const double C=low(high(cell[2]-pl,cell[3]-pr),
                               high(cell[4]-pl,cell[5]-pr))+(tau+a)*sq(r-l)/4/A;
            double d=0., credit=0.;
            if(r0>=r)d=d0;
            else if(r0>=r-.08){
                d=.5*d0;
                credit=d0*sq((1.+fabs(m))*(r-r0));
            }
            const double h=c+d, center=(c*j+d*k)/h;
            const double y=high(fabs(center+m*l),fabs(center+m*r));
            const double F=high(loss(l,f0,0.,h,y),loss(l,f1,f2,h,y));
            const double val=C+credit-c*d/h*sq(j-k)+F;
            best=high(best,val);
        }
        Z[i]=best;
    }
}
