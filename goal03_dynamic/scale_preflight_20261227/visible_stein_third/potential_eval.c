#include <stdint.h>
#include <complex.h>
#include <stddef.h>
#include <string.h>
typedef double complex Z;
typedef struct {uint8_t n,h[5],pad[2];double coef;} Row;
static Z wick(const Z*y,const uint8_t*h,int n,const double*q){
 Z a=1;
 for(int i=0;i<n;i++)a*=y[h[i]];
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(h[i]+h[j]==122){
  Z z=-1./q[h[i]];
  for(int k=0;k<n;k++)if(k!=i&&k!=j)z*=y[h[k]];
  a+=z;
  for(int k=i+1;k<n;k++)if(k!=j)for(int l=k+1;l<n;l++)if(l!=j&&h[k]+h[l]==122){
   Z w=1./(q[h[i]]*q[h[k]]);
   for(int m=0;m<n;m++)if(m!=i&&m!=j&&m!=k&&m!=l)w*=y[h[m]];
   a+=w;
  }
 }
 return a;
}
int eval(int n,int R,const Row*r,const Z*y,const double*q,Z*out){
 if(sizeof(Row)!=16)return -1;
 for(int i=0;i<n;i++){Z t=0;for(int j=0;j<R;j++)t+=r[j].coef*wick(y+123*i,r[j].h,r[j].n,q);out[i]=t;}
 return 0;
}
