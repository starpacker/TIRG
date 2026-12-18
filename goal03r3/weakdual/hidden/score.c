/* Static inflated coordinates; no transition flags or paths. */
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
      double *ans=out; out+=369;
      double pt=1/sqrt(fmax(1,ut[j]/56.25));
      double p=1/sqrt(fmax(1,uf[j]/56.25)),q=1/sqrt(fmax(1,ur[j]/56.25));
      FOR(i,62){
        double w=(i==61?1.:sqrt(2.));
        FOR(v,2){
          if(v && i==61) continue;
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?X.b[i].v[j]:X.b[i].u[j];
          double f=v?X.f[i].v[j]:X.f[i].u[j];
          double ref=i==61?f:(v?X.ref[i].v[j]:X.ref[i].u[j]);
          double err=u-t+p*f-q*ref;
          double f2=v?Y.f[i].v[j]:Y.f[i].u[j];
          double t2=v?Y.a[i].v[j]:Y.a[i].u[j],u2=v?Y.b[i].v[j]:Y.b[i].u[j];
          double flip=K[i]==45?1.:-1.;
          double err2=flip*(pt*f2+u2-t2)+q*ref;
          int idx=i+62*v;
          ans[idx]=w*q*ref;
          ans[123+idx]=w*err;
          ans[246+idx]=w*err2;
        }
      }
    }
    x+=123;
  }
}

PUB void bundle(int n,int m,const cv *x,const cv *coordinate,const int *K,const term *tab,int rows,
                const int *id,const int *dd,const int *ll,double *out){
  FOR(k,n){
    data X={0};
    moment(x,K,tab,rows,id,dd,ll,&X,1);
    double scale[B]={0},lw[B]={0};
    cv origin[62]={0},y[123]={0};
    FOR(i,62) EACH {
      double a=X.f[i].u[j],b=X.f[i].v[j];
      double u=x[i].u[j],v=x[i].v[j];
      scale[j]+=(i==61?1:2)*(a*a+b*b);
      lw[j]+=(i==61?1:2)*(u*u+v*v);
    }
    EACH {
      scale[j]=1/sqrt(fmax(1,scale[j]/56.25));
      lw[j]=.3*lw[j]-X.U[j];
    }
    FOR(i,62) EACH{
      double a=1-H*(K[i]+1);
      origin[i].u[j]=a*x[i].u[j]+H*(scale[j]*X.f[i].u[j]-X.a[i].u[j]);
      origin[i].v[j]=a*x[i].v[j]+H*(scale[j]*X.f[i].v[j]-X.a[i].v[j]);
    }
    FOR(l,m) {
      FOR(i,62) EACH{
        y[i].u[j]=origin[i].u[j]+sqrt(2*H)*coordinate[i].u[j];
        y[i].v[j]=i==61?0.:origin[i].v[j]+sqrt(2*H)*coordinate[i].v[j];
        y[122-i].u[j]=y[i].u[j];
        y[122-i].v[j]=-y[i].v[j];
      }
      data Y={0};
      moment(y,K,tab,rows,id,dd,ll,&Y,0);
      EACH {
        double a=X.U[j]-Y.U[j],b=X.W[j]-Y.W[j];
        FOR(i,62) FOR(v,2){
          double c=i==61?1.:2.;
          double r=v?x[i].v[j]:x[i].u[j],s=v?y[i].v[j]:y[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?Y.a[i].v[j]:Y.a[i].u[j];
          double t1=v?X.b[i].v[j]:X.b[i].u[j],u1=v?Y.b[i].v[j]:Y.b[i].u[j];
          double q=1.+K[i];
          double g=q*r+t,h=q*s+u,gg=q*r+t1,hh=q*s+u1;
          a+=c*(.5*(s-r)*(t+u)+H/4*(g*g-h*h));
          b+=c*(.5*(s-r)*(t1+u1)+H/4*(gg*gg-hh*hh));
        }
        *out++=lw[j];*out++=a;*out++=b;
      }
      coordinate+=123;
    }
    x+=123;
  }
}
