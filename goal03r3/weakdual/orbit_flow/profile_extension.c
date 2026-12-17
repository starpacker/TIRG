/* One-field quadrature only. Reuse the frozen sparse pair contractions.
   The included two-field entry point is never called by this experiment. */
#include "../../visible/profile/profile.c"

PUB void single(int n,const cv *x,const int *K,const term *tab,int rows,
                const int *id,const int *dd,const int *ll,double *out){
  FOR(k,n){
    data X={0},Y={0};
    cv flip[123];
    FOR(i,123) EACH {
      double f=K[i]==45?1.:-1.;
      flip[i].u[j]=x[i].u[j]*f;
      flip[i].v[j]=x[i].v[j]*f;
    }
    moment(x,K,tab,rows,id,dd,ll,&X,1);
    moment(flip,K,tab,rows,id,dd,ll,&Y,0);
    double uf[B]={0},ur[B]={0};
    FOR(i,62) EACH {
      double a=X.f[i].u[j],b=X.f[i].v[j],u=X.ref[i].u[j],v=X.ref[i].v[j];
      if(i==61){u=a;v=b=0;}
      uf[j]+=(i==61?1:2)*(a*a+b*b);
      ur[j]+=(i==61?1:2)*(u*u+v*v);
    }
    EACH{
      double z=0,c=0;
      double p=1/sqrt(fmax(1,uf[j]/56.25)),q=1/sqrt(fmax(1,ur[j]/56.25));
      FOR(i,62){
        double w=(i==61?1.:2.);
        FOR(v,2){
          double r=v?x[i].v[j]:x[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?X.b[i].v[j]:X.b[i].u[j];
          double f=v?X.f[i].v[j]:X.f[i].u[j];
          double ref=i==61?f:(v?X.ref[i].v[j]:X.ref[i].u[j]);
          double err=u-t+p*f-q*ref;
          c+=w*H/2*q*ref*err;
          z+=w*r*r;
        }
      }
      *out++=.3*z-X.U[j];
      *out++=(X.U[j]-Y.U[j])/2;
      *out++=H/4*fmin(56.25,ur[j]);
      *out++=c;
      *out++=X.W[j]-X.U[j];
    }
    x+=123;
  }
}
