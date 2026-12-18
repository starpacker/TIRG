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
    moment(flip,K,tab,rows,id,dd,ll,&Y,1);
    double uf[B]={0},ur[B]={0},ut[B]={0};
    FOR(i,62) EACH {
      double a=X.f[i].u[j],b=X.f[i].v[j],u=X.ref[i].u[j],v=X.ref[i].v[j];
      double tt=Y.f[i].u[j],uu=Y.f[i].v[j];
      if(i==61){u=a;v=b=uu=0;}
      ut[j]+=(i==61?1:2)*(tt*tt+uu*uu);
      uf[j]+=(i==61?1:2)*(a*a+b*b);
      ur[j]+=(i==61?1:2)*(u*u+v*v);
    }
    EACH{
      double z=0,c=0,ct=0,b=0,l=0;
      double pt=1/sqrt(fmax(1,ut[j]/56.25));
      double p=1/sqrt(fmax(1,uf[j]/56.25)),q=1/sqrt(fmax(1,ur[j]/56.25));
      FOR(i,62){
        double w=(i==61?1.:2.);
        FOR(v,2){
          double r=v?x[i].v[j]:x[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?X.b[i].v[j]:X.b[i].u[j];
          double f=v?X.f[i].v[j]:X.f[i].u[j];
          double ref=i==61?f:(v?X.ref[i].v[j]:X.ref[i].u[j]);
          double err=u-t+p*f-q*ref;
          double f2=v?Y.f[i].v[j]:Y.f[i].u[j];
          double t2=v?Y.a[i].v[j]:Y.a[i].u[j],u2=v?Y.b[i].v[j]:Y.b[i].u[j];
          double flip=K[i]==45?1.:-1.;
          double err2=flip*(pt*f2+u2-t2)+q*ref;
          double d=(err-err2)/2;
          b+=w*d*d;
          l+=w*d*ref;
          c+=w*H/2*q*ref*err;
          ct-=w*H/2*q*ref*err2;
          z+=w*r*r;
        }
      }
      *out++=.3*z-X.U[j];
      *out++=H/2*fmax(0.,b-(ur[j]>0.?l*l/ur[j]:0.));
      *out++=H/4*fmin(56.25,ur[j]);
      *out++=c;
      *out++=X.W[j]-X.U[j];
      *out++=.3*z-Y.U[j];
      *out++=ct;
      *out++=Y.W[j]-Y.U[j];
    }
    x+=123;
  }
}
