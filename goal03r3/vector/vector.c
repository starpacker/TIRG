/* Evaluates an algebraic function on two static quadrature blocks, stride eight. */
#include <math.h>
#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define N 8
#define EACH for(int t=0;t<N;++t)
#define FOR(i,n) for(int i=0;i<(n);++i)
typedef struct{double re[N],im[N];} C;
typedef struct{int i,j,s,f,k;} pair;
static void conjcopy(C *x,int i){
    if(i<61) EACH{
        x[122-i].re[t]= x[i].re[t];
        x[122-i].im[t]=-x[i].im[t];
    }
}
API void force(int n,const C *xx,const C *yy,const int *K,const pair *tab,int rows,
               const int *ll,C *GX,C *GY,C *F,C *J,double *stats,C *S, const double *co,C *DX,C *DY,C *J0){
    FOR(index,n){
        const C *x=xx+index*123,*y=yy+index*123;
        C *gx=GX+index*123,*gy=GY+index*123,*f=F+index*123,*jout=J+index*123;
        C *dx=DX+index*123,*dy=DY+index*123,*jl=J0+index*123;
        C xs[925]={0},ys[925]={0},ds[925]={0};
        FOR(k,rows){
            int i=tab[k].i,j=tab[k].j,s=tab[k].s,fi=tab[k].f;
            double a=i==j?1.:2.;
            double c=a*.01*tab[k].k;
            EACH{
                double r=x[i].re[t],u=x[i].im[t],p=x[j].re[t],q=x[j].im[t];
                double v=y[i].re[t],w=y[i].im[t],z=y[j].re[t],l=y[j].im[t];
                double A=r*p-u*q,B=r*q+u*p;
                xs[s].re[t]+=a*A;xs[s].im[t]+=a*B;
                ys[s].re[t]+=a*(v*z-w*l);ys[s].im[t]+=a*(v*l+w*z);
                ds[s].re[t]+=a*((v-r)*(z-p)-(w-u)*(l-q));
                ds[s].im[t]+=a*((v-r)*(l-q)+(w-u)*(z-p));
                if(fi>=0 && fi<=61){
                    f[fi].re[t]+=c*A;f[fi].im[t]+=c*B;
                    dx[fi].re[t]+=co[k]*A;dx[fi].im[t]+=co[k]*B;
                    dy[fi].re[t]+=co[k]*(v*z-w*l);
                    dy[fi].im[t]+=co[k]*(v*l+w*z);
                }
            }
        }
        if(S)FOR(m,925)S[925*index+m]=xs[m];
        double u[N]={0},v[N]={0},ratio[N]={0};
        FOR(i,62){
            C a={0},b={0};
            FOR(r,123){
                int s=ll[i*123+r];
                EACH{
                    a.re[t]+=x[r].re[t]*xs[s].re[t]-x[r].im[t]*xs[s].im[t];
                    a.im[t]+=x[r].re[t]*xs[s].im[t]+x[r].im[t]*xs[s].re[t];
                    b.re[t]+=y[r].re[t]*ys[s].re[t]-y[r].im[t]*ys[s].im[t];
                    b.im[t]+=y[r].re[t]*ys[s].im[t]+y[r].im[t]*ys[s].re[t];
                }
            }
            double h=1.+K[i],p=i==61?1:2;
            EACH{
                double ur=x[i].re[t],ui=x[i].im[t],vr=y[i].re[t],vi=y[i].im[t];
                double ar=a.re[t]/6,ai=a.im[t]/6,br=b.re[t]/6,bi=b.im[t]/6;
                double gr=h*ur+ar,gi=h*ui+ai,hr=h*vr+br,hi=h*vi+bi;
                gx[i].re[t]=gr;gx[i].im[t]=gi;gy[i].re[t]=hr;gy[i].im[t]=hi;
                u[t]+=p*(ar*ur+ai*ui)/4;
                v[t]+=p*(br*vr+bi*vi)/4;
                ratio[t]+=p*(.5*((vr-ur)*(ar+br)+(vi-ui)*(ai+bi))
                               +.00025*(gr*gr+gi*gi-hr*hr-hi*hi));
            }
            conjcopy(gx,i);conjcopy(gy,i);conjcopy(f,i);conjcopy(dx,i);conjcopy(dy,i);
        }
        EACH{
            stats[3*(N*index+t)]=u[t];stats[3*(N*index+t)+1]=v[t];
            stats[3*(N*index+t)+2]=u[t]-v[t]+ratio[t];
        }
        FOR(i,62){
            C a={0},bl={0};
            FOR(r,123){
                int s=ll[i*123+r];
                EACH{
                    double wr=(x[r].re[t]+2*y[r].re[t])/6,wi=(x[r].im[t]+2*y[r].im[t])/6;
                    double s1=.0005*(gy[r].re[t]-(1+K[r])*y[r].re[t]),s2=.0005*(gy[r].im[t]-(1+K[r])*y[r].im[t]);
                    bl.re[t]+=s1*ys[s].re[t]-s2*ys[s].im[t];
                    bl.im[t]+=s1*ys[s].im[t]+s2*ys[s].re[t];
                    a.re[t]+=wr*ds[s].re[t]-wi*ds[s].im[t]
                        -.0005*(gy[r].re[t]*ys[s].re[t]-gy[r].im[t]*ys[s].im[t]);
                    a.im[t]+=wr*ds[s].im[t]+wi*ds[s].re[t]
                        -.0005*(gy[r].re[t]*ys[s].im[t]+gy[r].im[t]*ys[s].re[t]);
                }
            }
            EACH{
                jout[i].re[t]=a.re[t]-.001*(1+K[i])*gy[i].re[t];
                jout[i].im[t]=a.im[t]-.001*(1+K[i])*gy[i].im[t];
            }
            EACH{
                jl[i].re[t]=jout[i].re[t]+bl.re[t];
                jl[i].im[t]=jout[i].im[t]+bl.im[t];
            }
            conjcopy(jout,i);conjcopy(jl,i);
        }
    }
}
