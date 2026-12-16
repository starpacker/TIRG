/* Phase-averaging quadrature integrands. Input is a batch of static
   Gaussian coordinate pairs. No Markov kernel calls or dynamic updates. */
#include <math.h>
#include <stdint.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
#define B 8
#define H .001
#define FOR(i,n) for(int i=0;i<(n);i++)
#define EACH for(int j=0;j<B;j++)
typedef struct {double u[B],v[B];} cv;
typedef struct {int i,k,m,f,g;} term;
typedef struct {cv a[123],b[123],f[123],ref[62];double U[B],W[B];} data;
static void moment(const cv *x,const int *K,const term *tab,int rows,const int *id,
                   const int *dd,const int *ll,data *out,int first){
  cv sq[925]={0},sl[925]={0},active[123]={0};
  FOR(t,rows){
    int i=tab[t].i,k=tab[t].k,m=tab[t].m;
    double c=i==k?1:2;
    int use=K[i]!=45 && K[k]!=45;
    int f=tab[t].f;
    double a=.01*tab[t].g;
    EACH{
      double r=c*(x[i].u[j]*x[k].u[j]-x[i].v[j]*x[k].v[j]);
      double s=c*(x[i].v[j]*x[k].u[j]+x[i].u[j]*x[k].v[j]);
      sq[m].u[j]+=r;
      sq[m].v[j]+=s;
      if(use){
        sl[m].u[j]+=r;
        sl[m].v[j]+=s;
      }
      if(first && f>=0 && f<61){
        active[f].u[j]+=a*r;
        active[f].v[j]+=a*s;
        if(K[f]!=45 && use){
          out->ref[f].u[j]+=a*r;
          out->ref[f].v[j]+=a*s;
        }
      }
    }
  }
  cv sh[925]={0};
  FOR(i,123) if(K[i]==45) EACH{
    double r=x[i].u[j],s=x[i].v[j];
    sh[dd[i]].u[j]+=r*r-s*s;
    sh[dd[i]].v[j]+=2*r*s;
    sh[id[61]].u[j]+=r*r+s*s;
  }
  FOR(i,62){
    cv a={0},b={0};
    FOR(k,123){
      int m=ll[i*123+k];
      double fac=K[i]!=45 ? (K[k]!=45 ? 1:0) : (k==i||k==122-i ? 3:0);
      EACH{
        double r=x[k].u[j],s=x[k].v[j];
        a.u[j]+=r*sq[m].u[j]-s*sq[m].v[j];
        a.v[j]+=s*sq[m].u[j]+r*sq[m].v[j];
        if(fac){
          b.u[j]+=fac*(r*sl[m].u[j]-s*sl[m].v[j])+3*(r*sh[m].u[j]-s*sh[m].v[j]);
          b.v[j]+=fac*(s*sl[m].u[j]+r*sl[m].v[j])+3*(s*sh[m].u[j]+r*sh[m].v[j]);
        }
      }
    }
    double c=(i==61?1.:2.);
    EACH{
      double r=x[i].u[j],s=x[i].v[j],sub=(K[i]==45?r*r+s*s:0.);
      out->a[i].u[j]=a.u[j]/6;
      out->a[i].v[j]=a.v[j]/6;
      out->b[i].u[j]=b.u[j]/6-r*sub;
      out->b[i].v[j]=b.v[j]/6-s*sub;
      out->U[j]+=c*(out->a[i].u[j]*r+out->a[i].v[j]*s)/4;
      out->W[j]+=c*(out->b[i].u[j]*r+out->b[i].v[j]*s)/4;
    }
    out->f[i]=active[i];
  }
}
PUB void evaluate(int n,const cv *x,const cv *y,const int *K,const term *tab,int rows,
                  const int *id,const int *dd,const int *ll,const double *eta,double *out){
  FOR(k,n){
    data X={0},Y={0};
    moment(x,K,tab,rows,id,dd,ll,&X,1);
    const cv *old=y;
    cv yy[123]={0};
    double v2[B]={0};
    FOR(i,62) EACH {
      double r=.6*x[i].u[j]-X.a[i].u[j],s=i==61?0.:.6*x[i].v[j]-X.a[i].v[j];
      v2[j]+=(i==61?1.:2.)*(r*r+s*s)*H/2;
      yy[i].u[j]=r;
      yy[i].v[j]=s;
    }
    FOR(i,62) EACH {
      double scale=H*sqrt(1+1/sqrt(fmax(v2[j],1.e-100)))*eta[j];
      yy[i].u[j]=old[i].u[j]+scale*yy[i].u[j];
      yy[i].v[j]=old[i].v[j]+scale*yy[i].v[j];
      yy[122-i].u[j]=yy[i].u[j];
      yy[122-i].v[j]=-yy[i].v[j];
    }
    y=yy;
    moment(y,K,tab,rows,id,dd,ll,&Y,0);
    EACH{
      double a=X.U[j]-Y.U[j],b=X.W[j]-Y.W[j],z=0,lp=0,e=0,o=0;
      double g2=0,f2=0;
      FOR(i,62){
        double c=i==61?1:2;
        double g=X.b[i].u[j]-1.67*x[i].u[j],u=X.b[i].v[j]-1.67*x[i].v[j];
        double r=X.ref[i].u[j],s=X.ref[i].v[j];
        g2+=c*(g*g+u*u);
        f2+=c*(r*r+s*s);
      }
      double eg=g2>4?2/sqrt(g2):1,ef=f2>4?2/sqrt(f2):1;
      FOR(i,62){
        double c=(i==61?1.:2.);
        FOR(v,2){
          double r=v?x[i].v[j]:x[i].u[j],s=v?y[i].v[j]:y[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?Y.a[i].v[j]:Y.a[i].u[j];
          double l=v?X.b[i].v[j]:X.b[i].u[j],m=v?Y.b[i].v[j]:Y.b[i].u[j];
          double f=v?X.f[i].v[j]:X.f[i].u[j];
          double q=1.+K[i],dr=.6*r-t;
          double g=q*r+t,h=q*s+u,gg=q*r+l,hh=q*s+m;
          a+=c*(.5*(s-r)*(t+u)+H/4*(g*g-h*h));
          b+=c*(.5*(s-r)*(l+m)+H/4*(gg*gg-hh*hh));
          z+=c*r*r;
          lp+=c*(.5*(s-(1-H*(q+.6))*r)*dr-H/4*dr*dr);
          l=1.67*r+eg*(l-1.67*r);
          f-=ef*(v?X.ref[i].v[j]:X.ref[i].u[j]);
          e+=c*H/4*((t-l)*(t-l)+f*f);
          o+=c*H/2*(l-t)*f;
        }
      }
      *out++=.3*z-X.U[j];
      *out++=X.W[j]-X.U[j];
      *out++=e;
      *out++=o;
      double ell=1+1/sqrt(fmax(v2[j],1.e-100)),t=1+ell*v2[j],p=lp+v2[j]/2;
      *out++=.5*log(t)+lp-.5*ell*p*p/t;
      *out++=x[61].u[j];
      *out++=a;
      *out++=b;
    }
    x+=123;y=old+123;eta+=B;
  }
}
