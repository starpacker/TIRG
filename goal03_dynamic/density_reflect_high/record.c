/* Incoming H grouped by unordered P (one or two removed legs), survivors I.
   Input records are normalized orbit coefficients. Each duplicate leg is labelled. */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef struct{B n,h[7];double unused;} Input;
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
static int dim,cap,nraw,offset[123],qq[123],occ[123];
static int *head;static int64_t *keys;
static double *store;
enum{SIZE=1<<21};
API int start(int rank,int slots,const int*p,const int*k,int a,int b,int64_t *out,double*table){
    head=calloc(SIZE,sizeof(int));
    CHECK(head && rank>0 && rank<=60 && slots<SIZE/2);
    cap=slots;dim=rank;keys=out;store=table;nraw=1;
    memcpy(offset,p,sizeof(offset));memcpy(qq,k,sizeof(qq));
    memset(occ,0,sizeof(occ));
    if(a>=0){occ[a]=1;occ[122-a]=8;}
    if(b>=0){occ[b]=64;occ[122-b]=512;}
    return 0;
}
static inline int push(int64_t key,const double*z){
    uint32_t j=((uint32_t)key*2654435769u)>>11;
    while(head[j] && keys[head[j]]!=key)j=(j+1)&(SIZE-1);
    if(!head[j]){CHECK(nraw<cap);head[j]=nraw;keys[nraw++]=key;}
    double*a=store+((size_t)head[j])*dim*dim;
    for(int q=0;q<dim;q++)
        for(int l=0;l<dim;l++)a[q*dim+l]+=z[q]*z[l];
    return 0;
}
API int addwords(const Input*x,const double*z,int rows,int v){
    for(int l=0;l<rows;l++){
        int n=x[l].n;if(n+v<4)continue;
        const B*h=x[l].h;int K=0,R=0;
        for(int i=0;i<n;i++){K+=qq[h[i]];R+=occ[h[i]];}
        for(int i=0;i<n;i++){
            int u=h[i],p=offset[u];
            // p in -1098..1098. Keys use 64 bits using compact 13-adic wave packing.
            int64_t key=n+16*(K-qq[u]+64*(1099+p+2199LL*(R-occ[u])));
            CHECK(!push(key,z+l*dim));
            if(n+v<6)continue;
            for(int j=0;j<i;j++){
                int t=h[j];
                int64_t idx=n+8+16*(K-qq[u]-qq[t]+64*(1099+p+offset[t]+2199LL*(R-occ[u]-occ[t])));
                CHECK(!push(idx,z+l*dim));
            }
        }
    }
    return nraw;
}
API void stopraw(void){free(head);}
