/* Static potential on two T orientations and all distinct shell pairs.
   No transition integrals are evaluated. The real Fourier array is conjugate. */
#include <math.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
#define N 8
#define FOR(i,n) for(int i=0;i<(n);i++)
#define EACH for(int k=0;k<N;k++)
typedef struct {double x[N],y[N];} vec;
typedef struct {int i,j,q,t;} term;

PUB void field(int batches,const vec *X,const term *pairs,int np,const term *shell,
               const term *mixed,int modes,int origin,double *out){
    FOR(b,batches){
        vec L[829]={0},U[829]={0},V[829]={0},Y[829]={0};
        double fourth[N]={0};
        FOR(t,np){
            term row=pairs[t];
            int i=row.i,j=row.j,q=row.q;
            double w=(i==j)?1:2;
            EACH{
                double a=w*(X[i].x[k]*X[j].x[k]-X[i].y[k]*X[j].y[k]);
                double c=w*(X[i].x[k]*X[j].y[k]+X[i].y[k]*X[j].x[k]);
                U[q].x[k]+=a; U[q].y[k]+=c;
                double s=row.t==1?-1.:1.;
                V[q].x[k]+=s*a; V[q].y[k]+=s*c;
                if(!row.t){L[q].x[k]+=a; L[q].y[k]+=c;}
            }
        }
        FOR(t,12){
            term row=shell[t];
            int i=row.i;
            EACH{
                double a=X[i].x[k],c=X[i].y[k],r=a*a+c*c;
                Y[origin].x[k]+=2*r;
                Y[row.q].x[k]+=a*a-c*c; Y[row.q].y[k]+=2*a*c;
                Y[row.t].x[k]+=a*a-c*c; Y[row.t].y[k]-=2*a*c;
                fourth[k]+=6*r*r;
            }
        }
        EACH{
            double u=0,v=0,z=-2*fourth[k];
            FOR(i,modes){
                double a=U[i].x[k],c=U[i].y[k];
                u+=a*a+c*c;
                a=V[i].x[k];c=V[i].y[k];v+=a*a+c*c;
                double e=Y[i].x[k],f=Y[i].y[k];
                a=L[i].x[k];c=L[i].y[k];
                z+=a*a+c*c+6*(a*e+c*f)+3*(e*e+f*f);
            }
            *out++=u/24;*out++=v/24;*out++=z/24;
            FOR(t,66){
                term row=mixed[t];
                double a=X[row.i].x[k],c=X[row.i].y[k];
                double p=X[row.j].x[k],q=X[row.j].y[k];
                *out++=-(a*p-c*q)*L[row.q].x[k]-(a*q+c*p)*L[row.q].y[k]
                     -(a*p+c*q)*L[row.t].x[k]-(c*p-a*q)*L[row.t].y[k];
            }
        }
        X+=123;
    }
}

