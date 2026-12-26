/* Fused evaluator of the archived third-Hodge reference coefficients.
Double diagnostic, not the outward integer proof. */
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#include <string.h>
typedef double complex Z;
typedef struct {uint8_t n,w[5],pad[2];int64_t P,G,K[25],H[25],A[5];} Row;
typedef struct {uint8_t out,in,d,L[4];double p,g,a;} Term;
static Term *pt,*kt;static size_t np,nk,cp,ck;static double q[123];
static void add(Term **t,size_t *n,size_t *cap,Term z){if(*n==*cap){*cap=*cap?2**cap:16384;*t=realloc(*t,*cap*sizeof(Term));if(!*t)abort();}(*t)[(*n)++]=z;}
static void sort(uint8_t*x,int n){for(int i=1;i<n;i++){uint8_t v=x[i];int j=i;while(j&&x[j-1]>v){x[j]=x[j-1];j--;}x[j]=v;}}
static int fac(int n){int a=1;for(int i=2;i<=n;i++)a*=i;return a;}
static int mult(const uint8_t*x,int n){int m=1,c=1;for(int j=1;j<n;j++)if(x[j]==x[j-1])c++;else{m*=fac(c);c=1;}return m*fac(c);}
int prepare(int nr,const Row*r,const uint8_t*gr,const double*qq){
 if(sizeof(Row)!=464)return -1;
 memcpy(q,qq,123*sizeof(double));np=nk=cp=ck=0;pt=kt=0;
 for(int j=0;j<nr;j++){
  int n=r[j].n,d=n-1;uint8_t uniq[48][5]={{0}};int nu=0;
  for(int g=0;g<48;g++){
   uint8_t w[5]={0},s[5]={0};for(int l=0;l<n;l++)w[l]=s[l]=gr[123*g+r[j].w[l]];sort(s,n);
   int seen=0;for(int l=0;l<nu;l++)if(!memcmp(s,uniq[l],n)){seen=1;break;}if(seen)continue;memcpy(uniq[nu++],s,n);
   for(int i=0;i<n;i++){
    if(i&&r[j].w[i]==r[j].w[i-1])continue;
    Term t={0};t.out=122-w[i];t.d=d;int l=0;for(int a=0;a<n;a++)if(a!=i)t.L[l++]=w[a];sort(t.L,d);
    double f=(double)fac(d)/mult(t.L,d)/4503599627370496.0;t.p=f*r[j].P;t.g=f*r[j].G;t.a=f*r[j].A[i]/fac(d);
    if(t.p||t.g||t.a)add(&pt,&np,&cp,t);
    for(int a=i+1;a<n;a++)if(r[j].w[a]!=r[j].w[i]&&r[j].w[a]!=r[j].w[a-1]){
     Term t={0};t.out=122-w[i];t.in=w[a];t.d=d-1;int l=0;for(int b=0;b<n;b++)if(b!=i&&b!=a)t.L[l++]=w[b];sort(t.L,d-1);
     t.p=(double)fac(d-1)/mult(t.L,d-1)*r[j].K[5*i+a]/4503599627370496.0;
     if(t.p)add(&kt,&nk,&ck,t);
    }
   }
  }
 }
 return 0;
}
static Z wick(const Z*y,const uint8_t*L,int d){
 Z p=1.;for(int j=0;j<d;j++)p*=y[L[j]];
 for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)if(L[j]==122-L[i]){
  Z v=1./q[L[i]];for(int k=0;k<d;k++)if(k!=i&&k!=j)v*=y[L[k]];p-=v;
 }
 if(d==4)for(int j=1;j<4;j++)if(L[j]==122-L[0]){
  int k=1+(j==1),l=6-j-k;if(L[l]==122-L[k])p+=1./(q[L[0]]*q[L[k]]);
 }
 return p;
}
void fields(int n,const Z*ys,Z*G,Z*P,Z*A){
 for(int i=0;i<n;i++){const Z*y=ys+123*i;Z*g=G+123*i,*p=P+123*i,*a=A+123*i;for(int k=0;k<123;k++)g[k]=p[k]=a[k]=0;
 for(size_t j=0;j<np;j++){Term*t=pt+j;Z z=wick(y,t->L,t->d);g[t->out]+=z*t->g;p[t->out]+=z*t->p;a[t->out]+=z*t->a;}}
}
void kcontract(int n,const Z*ys,const Z*Vs,Z*out){
 for(int i=0;i<n;i++){const Z*y=ys+123*i,*v=Vs+123*i;Z*z=out+123*i;for(int k=0;k<123;k++)z[k]=0;
 for(size_t j=0;j<nk;j++){Term*t=kt+j;Z a=wick(y,t->L,t->d)*t->p;z[t->out]+=a*v[t->in];z[122-t->in]-=a*v[122-t->out];}}
}
size_t countp(){return np;}size_t countk(){return nk;}
void release(){free(pt);free(kt);pt=kt=0;}
