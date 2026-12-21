/* Integer row outer products. Little endian only. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef __int128 I;
typedef struct {unsigned char key[16]; int64_t a,v;} Row;
static int order(const void* p,const void* q){
    const Row *a=p,*b=q;
    int l=memcmp(a->key,b->key,16);
    return l ? l : (a->a>b->a)-(a->a<b->a);
}
API int64_t accumulate(int64_t n, I* h, Row* x, int64_t len) {
    if(sizeof(Row)!=32 || n>30000 || len>100000000)return -1;
    qsort(x,len,sizeof(Row),order);
    int64_t rows=0;
    for(int64_t a=0,b;a<len;a=b){
        int64_t s=x[a].a>0 ? 1 : -1;
        rows++;
        for(b=a;b<len&&!memcmp(x[a].key,x[b].key,16);b++){
            int64_t i=s*x[b].a-1;
            if(i<0||i>=n||(b>a && x[b-1].a>=x[b].a))return -1;
            I v=s*(I)x[b].v;
            for(int64_t k=a;k<=b;k++){
                int64_t j=s*x[k].a-1;
                int64_t m=i>j?i:j,u=i+j-m;
                h[m*(m+1)/2+u]+=v*x[k].v;
            }
        }
    }
    return rows;
}
API int finalize(int64_t n, const I* h, int64_t charge, int64_t *out){
    I grid=(I)1<<40;
    for(int64_t i=0;i<n;i++){
        for(int64_t j=0;j<=i;j++){
            I z=h[i*(i+1)/2+j]/grid-(i==j?charge:0);
            if(z>INT64_MAX||z<INT64_MIN)return 0;
            out[i*n+j]=(int64_t)z;
        }
    }
    return 1;
}
