/* Two-column Fenchel trial on all high spectral rows, using unmodified signed coefficients. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
typedef int64_t L;
typedef uint64_t U;
typedef __int128 I;
enum{n=7959,cap=1<<19,den=1<<24};
static U first[cap],rest[cap],bits[cap];
static I XX[cap][2],T[cap][2],U0[n][2],M[131072][3];
static L Q[123],coeff[n][2],tau[131072];
static U rows=0;
static int slot(const U *x){
    U a=x[0]*11400714819323198485ULL+x[1]*98765432109876543ULL;
    int j=(a>>(64-19));
    while((first[j]||rest[j])&&(first[j]!=x[0]||rest[j]!=x[1]))j=(j+1)&(cap-1);
    return j;
}
API int start(const L *q,const L *v,const L *t){
    memcpy(Q,q,sizeof(Q));memcpy(coeff,v,sizeof(coeff));memcpy(tau,t,sizeof(tau));
    memset(U0,0,sizeof(U0));memset(M,0,sizeof(M));rows=0;
    return 0;
}
API int push(const unsigned char *data,int count){
    CHECK(count<cap);
    memset(first,0,sizeof(first));memset(rest,0,sizeof(rest));memset(XX,0,sizeof(XX));
    for(int i=0;i<count;i++){
        const unsigned char *x=data+32*i;
        L k,v;
        memcpy(&k,x+16,8);memcpy(&v,x+24,8);
        if(k>=0||(!x[0]&&!x[1]))continue;
        k=-k-1;CHECK(k>=0&&k<n);
        U key[2];
        memcpy(key,x,16);
        int j=slot(key);
        if(!(first[j]||rest[j])){
            first[j]=key[0];rest[j]=key[1];
            int rate=1487*x[0];
            for(int l=1;l<16&&x[l];l++){CHECK(x[l]<=123);rate+=Q[x[l]-1];}
            CHECK(rate>72000&&rate<800000);
            int d=rate%4500;
            bits[j]=d;
            // Convert to rank and shell frequency. Uniqueness follows from 1487 coprime to 4500.
            int rank=x[0];
            for(int l=1;l<16&&x[l];l++)rank++;
            d=rank*1024+(rate-rank*1487)/4500;
            CHECK(d<131072&&tau[d]>0);
            bits[j]=d;
            rows++;
        }
        for(int l=0;l<2;l++){
            I p=(I)v*coeff[k][l];
            CHECK(!__builtin_add_overflow(XX[j][l],p,&XX[j][l]));
        }
    }
    for(int j=0;j<cap;j++)if(first[j]||rest[j]){
        int d=bits[j];
        for(int l=0;l<2;l++){
            I v=XX[j][l]/((I)1<<40);
            CHECK(v<((I)1<<58)&&v>-((I)1<<58));
            T[j][l]=v*tau[d]/den;
        }
        for(int l=0;l<3;l++){
            I p=T[j][l/2]*T[j][(l+1)/2];
            CHECK(!__builtin_add_overflow(M[d][l],p,&M[d][l]));
        }
    }
    for(int i=0;i<count;i++){
        const unsigned char *x=data+32*i;
        L k,v;
        memcpy(&k,x+16,8);memcpy(&v,x+24,8);
        if(k>=0||(!x[0]&&!x[1]))continue;
        U key[2];memcpy(key,x,16);
        int j=slot(key);k=-k-1;
        for(int l=0;l<2;l++){
            I p=T[j][l]*v;
            CHECK(!__builtin_add_overflow(U0[k][l],p,&U0[k][l]));
        }
    }
    return 0;
}
API U finish(I *w,I *m){
    memcpy(w,U0,sizeof(U0));memcpy(m,M,sizeof(M));
    return rows;
}
