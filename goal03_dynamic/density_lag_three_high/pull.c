/* Signed D3 creation -> D4 all annihilation, no high-dimensional trajectories. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef uint64_t L;
#define BITS 21
#define MASK ((1u<<BITS)-1)
#define KEY ((1ULL<<35)-1)
static L *table;
static const int *mom,*ell;
static int grid[32769];
static const double *weight;
static int find(L z){
    int h=z*11400714819323198485ULL>>(64-BITS);
    while(table[h]&&(table[h]&KEY)!=z)h=(h+1)&MASK;
    return h;
}
static inline L sorted(const B *H,int n){
    B V[7];
    for(int i=0;i<n;i++){
        int pos=i,k=H[i];
        while(pos&&V[pos-1]>k){V[pos]=V[pos-1];pos--;}
        V[pos]=k;
    }
    L code=0;
    for(int i=0;i<n;i++)code=code*128+V[i]+1;
    return code;
}
API int clear_map(void){free(table);table=NULL;return 0;}
API int init(int n,int count,const int*w,const int*m,const B*labels,const B*group,const double*waves){
    if(table||count<1||count>8||n<1)return -1;
    table=calloc(1u<<BITS,sizeof(L));
    if(!table)return -2;
    mom=w;ell=m;weight=waves;
    for(int j=0;j<=32768;j++)grid[j]=-1;
    for(int j=0;j<123;j++)grid[w[j]+16384]=j;
    int seen=0;
    for(int i=0;i<n;i++){
        const B*h=labels+6*i;
        int k=h[0];
        if(k<4||k>5)return -3;
        for(int t=0;t<count;t++){
            B u[5];
            for(int j=0;j<k;j++)u[j]=group[t*123+h[j+1]];
            L z=sorted(u,k);
            int hidx=find(z);
            L v=z+(((L)i+1)<<35);
            if(table[hidx]&&table[hidx]!=v)return -4;
            if(!table[hidx])seen++;
            table[hidx]=v;
        }
    }
    return seen;
}
static inline int split(const B*H,int n,int a,int b,int c,int q,const double *mult,double coef,double *v){
    int k=grid[mom[H[a]]+mom[H[b]]+(c>=0?mom[H[c]]:0)+16384];
    if(k<0)return 0;
    B V[6];int p=0;
    for(int i=0;i<n;i++)if(i!=a&&i!=b&&i!=c)V[p++]=H[i];
    V[p++]=k;
    L value=table[find(sorted(V,p))];
    if(!value)return -1;
    const double *U=weight+((value>>35)-1)*q;
    double w=coef*(c>=0?-1.:mult[H[a]*123+H[b]]);
    for(int j=0;j<q;j++)v[j]+=w*U[j];
    return 1;
}
API long long pull(int nt,int nq,int r,int z,int s,const B*target,const B*pairs,const double*coeff,const double*g,double*out){
    int n=r+z;
    if(n<6||n>7||s<1)return -2;
    long long used=0;
    for(int i=0;i<nt;i++)for(int h=0;h<nq;h++){
        B H[7];
        memcpy(H,target+i*r,r);
        memcpy(H+r,pairs+h*z,z);
        int f=0;
        for(int j=0;j<n;j++)f+=ell[H[j]];
        if(f<0||f>=64)return -3;
        double *v=out+(64*i+f)*s;
        for(int a=0;a<n;a++)for(int b=0;b<a;b++){
            if(n==6){
                int c=split(H,n,a,b,-1,s,g,coeff[h],v);
                if(c<0)return -4;
                used+=c;
            }
            for(int c=0;c<b;c++){
                int m=split(H,n,a,b,c,s,g,coeff[h],v);
                if(m<0)return -5;
                used+=m;
            }
        }
    }
    return used;
}
