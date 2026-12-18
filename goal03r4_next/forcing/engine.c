/* Static visible force and T4 moments, blocked real pairs. */
#include <math.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
#define F(i,n) for(int i=0;i<(n);++i)
#define E for(int j=0;j<8;++j)
typedef struct {double a[8],b[8];} pair;
PUB void price(int n,const pair *x,const int *tab,const int *off,const int *id,
    const int *tr,const double *co,int nr,const double *vec,const double *c,double *out){
    F(k,n){
        double power[8]={0},orb[8]={0};
        double s[8]={0},rho[8]={0},y[8]={0},u[8]={0},d[8]={0},l[8]={0};
        /* Nonzero-mode power, cubic average and fourth moment. */
        F(m,415){
            double ar[8]={0},br[8]={0};
            double a[8]={0},b[8]={0};
            for(int t=off[m];t<off[m+1];++t){
                const pair *X=x+tab[2*t],*Y=x+tab[2*t+1];
                double w=X==Y?1.:2.;
                E{
                    double re=w*(X->a[j]*Y->a[j]-X->b[j]*Y->b[j]);
                    double im=w*(X->a[j]*Y->b[j]+X->b[j]*Y->a[j]);
                    a[j]+=re;
                    b[j]+=im;
                    ar[j]+=re*vec[122+t];
                    br[j]+=im*vec[122+t];
                }
            }
            double w=m==414?1.:2.;
            E{y[j]+=w*(a[j]*a[j]+b[j]*b[j]);}
            if(id[m]>=0 || m==414){
                double wgt=c[5+(id[m]>=0?id[m]:61)];
                E{
                    double value=w*(ar[j]*ar[j]+br[j]*br[j]);
                    power[j]+=value;
                    orb[j]+=wgt*value;
                }
            }
            if(id[m]>=0){
                int i=id[m];
                E{s[j]+=2*(x[i].a[j]*a[j]+x[i].b[j]*b[j]);}
            }
        }
        F(t,nr){
            const pair *X=x+tr[3*t],*Y=x+tr[3*t+1],*Z=x+tr[3*t+2];
            E{u[j]+=co[t]*((X->a[j]*Y->a[j]-X->b[j]*Y->b[j])*Z->a[j]-
                        (X->a[j]*Y->b[j]+X->b[j]*Y->a[j])*Z->b[j]);}
        }
        F(i,61)E{
            double p=x[i].a[j]*x[i].a[j]+x[i].b[j]*x[i].b[j];
            d[j]+=vec[i]*p;
            l[j]+=vec[61+i]*p;
            rho[j]+=2*p;
        }
        E{
            double t=x[61].a[j],r=rho[j],q=1+.5*r,a=c[0],L=l[j]+c[1],z=c[2],f=u[j]+t*(L+a*t*t);
            double e=.5*(f*f-z)+(f*f*f*f-6*z*f*f+3*z*z)/24+d[j]+c[3]+c[4]*t*t;
            double W=exp(.3*(t*t+r)-(y[j]+4*t*s[j]+6*r*t*t+t*t*t*t)/24);
            double o=f*(1-z/2)+f*f*f/6;
            double u2=(1+e)*(1+e),v2=o*o;
            double b=.0005*orb[j]*fmin(1.,(.55/.016)/fmax(power[j],1.e-90));
            *out++=W*u2;
            *out++=W*v2;
            *out++=W*u2*u2;
            *out++=W*u2*v2;
            *out++=W*v2*v2;
            *out++=W*u2*u2*u2;
            *out++=W*u2*u2*v2;
            *out++=W*u2*v2*v2;
            *out++=W*v2*v2*v2;
            *out++=W*b;
            *out++=W*(b-.0001)*(b-.0001);
        }
        x+=123;
    }
}
