#include <complex.h>
#include <stddef.h>
typedef double complex Z;
typedef struct{int k,i,j;double u,p;} Row;
void evaluate(int n,int nr,const Row*rows,const double*q,const double*linear,const double*base,const Z*Y,Z*V0,Z*V1){
 for(int b=0;b<n;b++){
  const Z*y=Y+123*b;Z*u=V0+123*b,*v=V1+123*b;
  for(int k=0;k<123;k++){u[k]=0;v[k]=-base[k]-linear[k]*y[k];}
  for(int r=0;r<nr;r++){
   const Row*t=rows+r;
   Z z=y[t->i]*y[t->j];
   if(t->i+t->j==122)z-=1./q[t->i];
   u[t->k]+=t->u*z;v[t->k]+=(t->u-t->p)*z;
  }
 }
}
void Uadj(int n,int nr,const Row*rows,const Z*Y,const Z*X,Z*out){
 for(int b=0;b<n;b++){
  const Z*y=Y+123*b,*x=X+123*b;Z*v=out+123*b;
  for(int k=0;k<123;k++)v[k]=0;
  for(int r=0;r<nr;r++){
   const Row*t=rows+r;Z z=t->u*x[t->k];
   v[t->i]+=z*conj(y[t->j]);v[t->j]+=z*conj(y[t->i]);
  }
 }
}
