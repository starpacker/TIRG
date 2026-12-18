/* Fourier polynomial on an auxiliary unit sphere. No path dynamics. */
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
API void lines(int n,int m,int q,const int *trip,const double *weights,const double *ener,
               const double *x, double *out) {
    double re[123],im[123],gr[123],gi[123],hr[500],hi[500];
    for(int z=0;z<n;z++,x+=123,out+=4) {
        double norm=x[122]*x[122],a=0;
        for(int j=0;j<61;j++) {
            const double p=x[j]*x[j]+x[j+61]*x[j+61];
            norm+=p;a+=p*ener[j];
        }
        double g=sqrt(.5/norm);
        for(int j=0;j<61;j++) {
            re[j]=re[122-j]=x[j]*g;
            im[j]=x[j+61]*g;
            im[122-j]=-im[j];

        }
        re[61]=x[122]/sqrt(norm);im[61]=0.;
        for(int j=0;j<123;j++)gr[j]=gi[j]=0.;
        for(int j=0;j<q;j++)hr[j]=hi[j]=0.;
        for(int v=0;v<m;v++) {
            const int i=trip[v*3],j=trip[v*3+1],k=trip[v*3+2];
            const double w=weights[v];
            hr[i]+=w*(re[j]*re[k]-im[j]*im[k]);
            hi[i]+=w*(re[j]*im[k]+im[j]*re[k]);
        }
        double h=0;
        for(int j=0;j<61;j++) h+=2*(hr[j]*hr[j]+hi[j]*hi[j]);
        for(int v=0;v<m;v++) {
            const int i=trip[v*3],j=trip[v*3+1],k=trip[v*3+2];
            if(i>=61)break;
            const double w=weights[v]*.5;
            const double c=w*hr[i],d=w*hi[i];
            gr[j]+=c*re[k]+d*im[k];
            gi[j]+=d*re[k]-c*im[k];
            gr[k]+=c*re[j]+d*im[j];
            gi[k]+=d*re[j]-c*im[j];
        }
        double l=0;
        for(int j=0;j<61;j++) {
            const double p=gr[j]+gr[122-j]-h*re[j];
            const double q=gi[j]-gi[122-j]-h*im[j];
            l+=2*(p*p+q*q);
        }
        l+=h*h*re[61]*re[61];
        out[0]=a/norm;out[1]=sqrt(h);out[2]=sqrt(l);
        for(int j=61;j<q;j++)h+=2*(hr[j]*hr[j]+hi[j]*hi[j]);
        out[3]=sqrt(h);
    }
}
