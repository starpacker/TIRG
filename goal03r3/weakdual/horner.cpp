/* Replacement for the Horner loop only. All coefficients nonnegative. */
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
typedef double V __attribute__((vector_size(32),aligned(8)));
static inline double vmax(double u,double v){return u>v?u:v;}
template <int n>
inline void row(const double* p,const double* z,double* out,bool start) {
 V a[n],b[n];
 for(int k=0;k<n;k++){a[k]=V{};b[k]=((const V*)z)[k];}
 for(int j=34;j>=0;j--)
  for(int k=0;k<n;k++)a[k]=a[k]*b[k]+p[j];
 for(int k=0;k<n;k++){
    V t=a[k];
    if(!start){V u=((const V*)out)[k]; t=t>u?t:u;}
    ((V*)out)[k]=t;
 }
}
API void horner(int n,int m,int s,const double* p,const double* z,double* out){
 for(int i=0;i<n;i++){
  for(int l=0;l<2;l++){
   for(int r=0;r<3;r++,p+=35){
    int j=0;
    for(;j+24<=m;j+=24)row<6>(p,z+j,out+j,r==0);
    for(;j+4<=m;j+=4)row<1>(p,z+j,out+j,r==0);
    for(;j<m;j++){
      double v=0.;
      for(int k=34;k>=0;k--)v=v*z[j]+p[k];
      out[j]=r==0?v:vmax(v,out[j]);
    }
   }
   out+=m;
  }
  z+=s;
 }
}
