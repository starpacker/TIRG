/* Exact convolution support for U, W, and the band-limited active force. */
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define N 8
#define EACH for(int k=0;k<N;k++)
typedef struct{double r[N],i[N];} C;
API void sums(int n,const C *xx,const int *pairs,int m,const int *K,double *out){
 for(int j=0;j<n;j++){
    const C *x=xx+123*j;
    C a[829]={0},b[829]={0};
    for(int s=0;s<m;s++){
        int i=pairs[4*s],l=pairs[4*s+1],h=pairs[4*s+2],d=pairs[4*s+3];
        if(h>414) continue;
        double t=i==l?1:2;
        EACH {
            double u=t*(x[i].r[k]*x[l].r[k]-x[i].i[k]*x[l].i[k]);
            double v=t*(x[i].i[k]*x[l].r[k]+x[i].r[k]*x[l].i[k]);
            a[h].r[k]+=u;a[h].i[k]+=v;
            b[h].r[k]+=d*u;b[h].i[k]+=d*v;
        }
    }
    double *y=out+7*N*j;
    for(int i=0;i<123;i++) EACH {
        double v=x[i].r[k]*x[i].r[k]+x[i].i[k]*x[i].i[k];
        y[k]+=v;y[N+k]+=(1+K[i])*v;
    }
    for(int i=0;i<=414;i++) EACH {
        double t=i==414?1.:2.;
        y[2*N+k]+=t*(a[i].r[k]*a[i].r[k]+a[i].i[k]*a[i].i[k]);
        double v=t*(b[i].r[k]*b[i].r[k]+b[i].i[k]*b[i].i[k]);
        y[3*N+k]+=v;
        if(K[123+i]<=81){
            y[4*N+k]+=v;
            for(int h=0;h<2;h++){
              double r=h==0?1.48:2.28;
              double x=b[i].r[k]-r*a[i].r[k]-(i==414?114.-3.36*r:0.);
              double z=b[i].i[k]-r*a[i].i[k];
              y[(5+h)*N+k]+=t*(x*x+z*z);
            }
        }
    }
 }
}
