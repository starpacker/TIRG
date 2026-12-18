/* Four-field orbit reduction. No state update or accept flag. */
#include "../../goal03r3/visible/profile/profile.c"

static inline int flipV(int q){return (q==27||q==81)?-1:1;}
static void spectator(const cv *x,const int *K,cv *y) {
  FOR(i,123) {
    int s=flipV(K[i]);
    EACH{y[i].u[j]=s*x[i].u[j]; y[i].v[j]=s*x[i].v[j];}
  }
}
/* Write logweights W, barW and four M,N in the aligned real frame.
   Under T, every non-quadratic gradient contribution with odd # of 45
   legs changes sign. Compute both orientations independently. */
PUB void points(int n,const cv *x,const int *K,const term *tab,int rows,
                const int *id,const int *dd,const int *ll,double *out){
  FOR(k,n){
    FOR(label,4){
      cv z[123];data X={0};
      int sign[123];
      FOR(i,123){
        int t=(label&1) && K[i]!=45?-1:1;
        int s=(label&2)?flipV(K[i]):1;
        sign[i]=s*t;
        EACH{z[i].u[j]=s*t*x[i].u[j];z[i].v[j]=s*t*x[i].v[j];}
      }
      moment(z,K,tab,rows,id,dd,ll,&X,1);
      double uf[B]={0},ur[B]={0},q[B]={0};
      FOR(i,62) EACH {
        double a=X.f[i].u[j],b=X.f[i].v[j],u=X.ref[i].u[j],v=X.ref[i].v[j];
        if(i==61){u=a;b=v=0;}
        double r=x[i].u[j],s=x[i].v[j];
        uf[j]+=(i==61?1:2)*(a*a+b*b);
        ur[j]+=(i==61?1:2)*(u*u+v*v);
        q[j]+=(i==61?1:2)*(r*r+s*s);
      }
      EACH{
        double *vec=out;out+=248;
        *vec++=.3*q[j]-X.U[j];*vec++=.3*q[j]-X.W[j];
        double p=1/sqrt(fmax(1,uf[j]/56.25)),b=1/sqrt(fmax(1,ur[j]/56.25));
        FOR(i,62) FOR(v,2){
          if(v && i==61)continue;
          double w=(i==61?1.:sqrt(2.))*sign[i]*sqrt(H/4);
          double f=v?X.f[i].v[j]:X.f[i].u[j];
          double r=(i==61)?f:(v?X.ref[i].v[j]:X.ref[i].u[j]);
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?X.b[i].v[j]:X.b[i].u[j];
          vec[i+62*v]=w*(p*f-t);
          vec[123+i+62*v]=w*(b*r-u);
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
    data CX={0};cv cx[123];
    spectator(x,K,cx);
    moment(cx,K,tab,rows,id,dd,ll,&CX,0);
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
      data CY={0};cv cy[123];
      spectator(y,K,cy);
      moment(cy,K,tab,rows,id,dd,ll,&CY,0);
      EACH {
        double a=X.U[j]-Y.U[j],b=X.W[j]-Y.W[j],e=CX.W[j]-CY.W[j];
        FOR(i,62) FOR(v,2){
          double c=i==61?1.:2.;
          double r=v?x[i].v[j]:x[i].u[j],s=v?y[i].v[j]:y[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?Y.a[i].v[j]:Y.a[i].u[j];
          double t1=v?X.b[i].v[j]:X.b[i].u[j],u1=v?Y.b[i].v[j]:Y.b[i].u[j];
          double t2=flipV(K[i])*(v?CX.b[i].v[j]:CX.b[i].u[j]);
          double u2=flipV(K[i])*(v?CY.b[i].v[j]:CY.b[i].u[j]);
          double q=1.+K[i];
          double gs=q*r+t2,hs=q*s+u2;
          e+=c*(.5*(s-r)*(t2+u2)+H/4*(gs*gs-hs*hs-t2*t2+u2*u2));
          double g=q*r+t,h=q*s+u,gg=q*r+t1,hh=q*s+u1;
          a+=c*(.5*(s-r)*(t+u)+H/4*(g*g-h*h));
          b+=c*(.5*(s-r)*(t1+u1)+H/4*(gg*gg-hh*hh-t1*t1+u1*u1));
        }
        *out++=lw[j];*out++=a;*out++=b;*out++=e;
      }
      coordinate+=123;
    }
    x+=123;
  }
}
