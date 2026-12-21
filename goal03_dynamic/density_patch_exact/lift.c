/* Exact integer uncontracted lift. Canonical key filter adapted from density_seven/rank.c. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint8_t byte;
typedef __int128 I;
typedef uint64_t U;
#define OK(x) do{if(!(x))return -__LINE__;}while(0)
#define CAP (2361188+165966)
#define HASH (1u<<23)
typedef struct { U key; int64_t overlap; I value; int hits,seen; } Row;
static Row *entry;
static int *head,nrows;
static byte transform[48][123],minimum[123];
static U choices[123];
static int mode[123],q[123],lookup[131073];
static inline U pack(const byte *t,int n){
    U code=1;
    for(int i=0;i<n;++i)code=128*code+t[i];
    return code;
}
static inline U rotated(const byte *h,int n,int k){
    byte t[7];
    for(int i=0;i<n;i++){
        byte v=transform[k][h[i]];
        int j=i;
        while(j && t[j-1]>v){t[j]=t[j-1];--j;}
        t[j]=v;
    }
    return pack(t,n);
}
static inline U canonical(const byte *h,int n){
    int first=123;
    U mask=0;
    for(int k=0;k<n;k++){
        int t=h[k];
        if(minimum[t]<first){first=minimum[t];mask=0;}
        if(minimum[t]==first)mask|=choices[t];
    }
    U best=UINT64_MAX;
    while(mask){
        int k=__builtin_ctzll(mask);
        mask&=mask-1;
        U val=rotated(h,n,k);
        if(val<best)best=val;
    }
    return best;
}
static inline int find(U code){
    int j=(int)((code*11400714819323198485ULL)>>41);
    while(head[j] && entry[head[j]-1].key!=code)j=(j+1)&(HASH-1);
    return j;
}
static inline int emit(const byte *h,int n,I coeff,int factor){
    U key=canonical(h,n);
    int j=find(key);
    if(!head[j]){
        OK(nrows<CAP);
        entry[nrows].key=key;
        head[j]=++nrows;
    }
    Row *r=entry+head[j]-1;
    I change;
    OK(!__builtin_mul_overflow(coeff,(I)factor,&change));
    OK(!__builtin_add_overflow(r->value,change,&r->value));
    OK(r->hits<INT_MAX);
    ++r->hits;
    return 0;
}
API int setup(const int32_t* w,const int32_t* rates,const byte* maps){
    OK(!entry && !head && !nrows);
    head=calloc(HASH,sizeof(int));
    entry=calloc(CAP,sizeof(Row));OK(entry && head);
    memcpy(mode,w,sizeof(mode));memcpy(q,rates,sizeof(q));memcpy(transform,maps,sizeof(transform));
    for(int i=0;i<131073;i++)lookup[i]=-1;
    for(int i=0;i<123;i++){
        OK(mode[i]>=-13000 && mode[i]<=13000 && q[i]>=1487 && q[i]<=41987);
        OK(lookup[65536+mode[i]]==-1);
        lookup[65536+mode[i]]=i;
        minimum[i]=123;choices[i]=0;
        for(int j=0;j<48;j++){
            int t=transform[j][i];
            OK(t<123);
            if(t<minimum[i]){minimum[i]=t;choices[i]=0;}
            if(t==minimum[i])choices[i]|=1ULL<<j;
        }
    }
    return 0;
}
API int apply(const byte* data,int size,int n){
    OK(head && n>=4 && n<=5 && size>=0 && size<=10745);
    for(int m=0;m<size;m++){
        const byte *h=data+24*m;
        I x;
        memcpy(&x,h+8,16);
        int sum=0;
        for(int j=0;j<n;j++){OK(h[j]<123);sum+=mode[h[j]];}
        OK(!sum);
        if(!x)continue;
        for(int i=0;i<n;i++){
            byte t[7];
            for(int a=0,b=0;a<n;a++)if(a!=i)t[b++]=h[a];
            int p=h[i];
            for(int u=0;u<123;u++){
                t[n-1]=u;
                int r=mode[p]-mode[u];
                if(n==5){
                    int v=lookup[65536+r];
                    if(v>=u){
                        t[n]=v;
                        int raw=q[u]+q[v]-q[p]-22087;
                        OK(emit(t,6,x,3*(1+(u!=v))*raw)==0);
                    }
                }
                for(int v=u;v<123;v++){
                    int z=lookup[65536+r-mode[v]];
                    if(z<v)continue;
                    t[n]=v;t[n+1]=z;
                    int mu=u==z?1:(u==v || v==z ?3:6);
                    OK(emit(t,n+2,x,-25000*mu)==0);
                }
            }
        }
    }
    return nrows;
}
/* Signed grid residuals are diagnostic overlap inputs and never alter the exact lift. */
API int correlate(const byte* data,int count){
    OK(entry && count>=0 && count<1000000);
    int seen=0;
    for(int j=0;j<count;j++){
        const byte *row=data+34*j;
        int n=row[32]+256*row[33];
        if(n!=6 && n!=7)continue;
        byte v[7];
        int z=row[0],t=0;
        OK(z<=n);
        for(int i=0;i<n-z;i++){
            int k=(int)row[i+1]-1;
            OK(k>=0 && k<123 && k!=61);
            if(k>61)while(t<i+z)v[t++]=61;
            v[t++]=(byte)k;
        }
        while(t<n)v[t++]=61;
        int address=head[find(pack(v,n))];
        if(!address)continue;
        I y;memcpy(&y,row+16,16);
        OK(y>=INT64_MIN && y<=INT64_MAX);
        Row *r=&entry[address-1];
        OK(!r->seen);
        r->seen=1;r->overlap=(int64_t)y;
        seen++;
    }
    return seen;
}
API int extract(byte* dst,int off,int total){
    OK(entry && off>=0 && total>=0 && off<=nrows && total<=nrows-off);
    for(int j=0;j<total;j++){
        Row *r=&entry[off+j];
        U key=r->key;
        byte *v=dst+40*j;
        int n=key>=(1ULL<<49)?7:6;
        for(int i=n-1;i>=0;i--){v[i]=(byte)(key&127);key>>=7;}
        OK(key==1);
        int stable=0,sum=0;
        for(int i=0;i<n;i++){
            OK(v[i]<123 && (!i || v[i]>=v[i-1]));
            sum+=mode[v[i]];
        }
        OK(!sum);
        for(int k=0;k<48;k++){
            U z=rotated(v,n,k);
            OK(z>=r->key);
            if(z==r->key)stable++;
        }
        OK(stable && 48%stable==0);
        v[7]=(byte)n;
        memcpy(v+8,&r->value,16);
        memcpy(v+24,&r->overlap,8);
        memcpy(v+32,&r->hits,4);
        v[36]=(byte)(48/stable);v[37]=(byte)r->seen;
    }
    return nrows;
}
API void done(void){
    free(entry);free(head);
    head=NULL;entry=NULL;nrows=0;
}
