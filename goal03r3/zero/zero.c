/* Independent static recurrence on the frozen orbit quadrature modes.
   The two real Gaussian blocks are evaluated as one 246-dimensional point. */
#include "../orbit/pairs.c"
PUB void project(int n,const cv *x,const cv *y,const int *K,const term *tab,int rows,
                 const int *id,const int *dd,const int *ll,double *out){
  FOR(k,n){
    data X={0},Y={0};
    moment(x,K,tab,rows,id,dd,ll,&X,0);
    moment(y,K,tab,rows,id,dd,ll,&Y,0);
    cv y2[62]={0},d2[62]={0};
    FOR(t,rows){
      int i=tab[t].i,l=tab[t].k,m=tab[t].f;
      if(m<0 || m>61) continue;
      double c=i==l?1:2;
      EACH{
        double r=y[i].u[j],s=y[i].v[j],u=y[l].u[j],v=y[l].v[j];
        y2[m].u[j]+=c*(r*u-s*v);
        y2[m].v[j]+=c*(r*v+s*u);
        r-=x[i].u[j];s-=x[i].v[j];u-=x[l].u[j];v-=x[l].v[j];
        d2[m].u[j]+=c*(r*u-s*v);
        d2[m].v[j]+=c*(r*v+s*u);
      }
    }
    EACH{
      double A=X.U[j]-Y.U[j],z=0,lp=0,var=0,r2=0;
      double derivative=-H*.5*(y[61].u[j]+Y.a[61].u[j]);
      FOR(i,62){
        double c=i==61?1:2;
        FOR(v,2){
          double r=v?x[i].v[j]:x[i].u[j],s=v?y[i].v[j]:y[i].u[j];
          double t=v?X.a[i].v[j]:X.a[i].u[j],u=v?Y.a[i].v[j]:Y.a[i].u[j];
          double m=v?y2[i].v[j]:y2[i].u[j],q=v?d2[i].v[j]:d2[i].u[j];
          double g=(1+K[i])*r+t,h=(1+K[i])*s+u,dr=.6*r-t;
          A+=c*(.5*(s-r)*(t+u)+H/4*(g*g-h*h));
          z+=c*r*r;
          var+=H/2*c*dr*dr;
          lp+=c*(.5*(s-(1-H*(1.6+K[i]))*r)*dr-H/4*dr*dr);
          r2+=c*(s-r+H*g)*(s-r+H*g);
          derivative+=c*(q*(r/4+(s-r)/6)-H/4*h*m);
        }
      }
      *out++=.3*z-X.U[j];
      *out++=X.U[j];
      *out++=lp;
      *out++=var;
      *out++=r2;
      *out++=x[61].u[j];
      *out++=x[61].u[j]+X.a[61].u[j];
      *out++=A;
      *out++=derivative;
    }
    x+=123;y+=123;
  }
}
