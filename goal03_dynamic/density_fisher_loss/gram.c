/* Small pilot. Floating-point deterministic projection for a pair of visible outputs. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
typedef uint8_t b;
typedef uint64_t key;
typedef struct{b n,v[3]; double s;} Input;
typedef struct{key k;double z;} Entry;
static Entry *matrix;
static const double *q;
static uint32_t used;
#define CAP (1u<<22)
static void put(b *a,int n,double x){
 key k=1;
 b r[6];
 for(int i=0;i<n;i++){
   int j=i;
   while(j>0 && r[j-1]>a[i]){r[j]=r[j-1];j--;}
   r[j]=a[i];
 }
 for(int i=0;i<n;i++)k=(k<<7)|r[i];
 uint32_t l=(k*UINT64_C(11400714819323198485))>>42;
 while(matrix[l].k && matrix[l].k!=k)l=(l+1)&(CAP-1);
 if(!matrix[l].k){matrix[l].k=k;used++;}
 matrix[l].z+=x;
}
static void mul(const b *a,int n,const b *c,int t,b* u,int m,double x){
 if(!n){memcpy(u+m,c,t);put(u,m+t,x);return;}
 b i=a[n-1];u[m]=i;
 mul(a,n-1,c,t,u,m+1,x);
 for(int j=0;j<t;j++)if(i+c[j]==122){
   b v[3];for(int z=0,h=0;z<t;z++)if(j!=z)v[h++]=c[z];
   mul(a,n-1,v,t-1,u,m,x/q[i]);
 }
}
API int pair(int na,Input *a,int nb,Input *c,const double *q0,const b *mask,double *r,int *num, key *words,double *vals){
  q=q0;used=0;matrix=calloc(CAP,sizeof(Entry));if(!matrix)return -1;
  for(int i=0;i<na;i++){
    for(int j=0;j<nb;j++){
      b p[6];
      mul(a[i].v,a[i].n,c[j].v,c[j].n,p,0,a[i].s*c[j].s);
    }
    if(used>CAP*3/4){free(matrix);return -2;}
  }
  *num=0;
  for(int i=0;i<CAP;i++){
    key k=matrix[i].k;if(!k)continue;
    double z=matrix[i].z*matrix[i].z,Q=0;int c=0,n=0,m=0,last=-1,zero=0;
    for(;k>1;k>>=7){
      int j=k&127;c=(last==j?c+1:1);last=j;
      z*=c/q[j];n++;
      if(j==61)zero++;else if(!mask[j]){m++;Q+=q[j];}
    }
    r[n*7+m]+=z;
    if(Q>0)r[49+n*7+m]+=z/Q;
    else{
        if(*num>=2048){free(matrix);return -3;}
        words[*num]=matrix[i].k;vals[*num]=matrix[i].z;(*num)++;
        if(zero)r[98+n]+=z;
    }
    double Q0=Q+q[61]*zero;
    if(Q0>0)r[105+n]+=z/Q0;
  }
  free(matrix);return used;
}
