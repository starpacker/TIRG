/* Aggregate the degree-six projection after one generator substitution. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef __int128 I;
typedef uint64_t U;
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
#define MASK ((1u<<24)-1)
#define KEYS ((1ULL<<42)-1)
#define CAP 165966
static U *index0;
static byte keys[CAP][6],g[48][123];
static int count,mode[123],q[123],lut[131073];
static I mid[CAP];
static U rad[CAP],hits[CAP];
static inline U pack(byte w[6]){
    U key=0;
    for(int i=1;i<6;i++){
        byte x=w[i];int j=i;
        while(j && w[j-1]>x){w[j]=w[j-1];j--;}
        w[j]=x;
    }
    for(int i=0;i<6;i++)key=key*128+w[i];
    return key;
}
static inline uint32_t find(U key){
    uint32_t i=(uint32_t)((key*11400714819323198485ULL)>>40);
    while(index0[i] && (index0[i]&KEYS)!=key)i=(i+1)&MASK;
    return i;
}
static int identify(byte v[6]){
    U key=pack(v);
    U entry=index0[find(key)];
    if(entry)return (int)(entry>>42)-1;
    CHECK(count<CAP);
    int id=count++;
    U best=key;
    for(int r=0;r<48;r++){
        byte u[6];
        for(int j=0;j<6;j++)u[j]=g[r][v[j]];
        U k=pack(u);
        uint32_t pos=find(k);
        U val=k+(((U)id+1)<<42);
        CHECK(!index0[pos]||index0[pos]==val);
        index0[pos]=val;
        if(k<best)best=k;
    }
    for(int j=5;j>=0;j--){keys[id][j]=best&127;best>>=7;}
    return id;
}
static inline I absI(I x){return x<0?-x:x;}
static inline int emit(byte t[6],I x,I a,I b,int approx){
    CHECK(b>0 && b<=((I)1<<62) && absI(a)<2*b);
    int j=identify(t);CHECK(j>=0);
    I v=(x/b)*a+(x%b)*a/b;
    I err=1+(2*absI(a)+b-1)/b;
    if(approx)err+=approx*(1+(absI(x)+2)/1000000000000000000LL);
    CHECK(err<((I)1<<62));
    CHECK(!__builtin_add_overflow(mid[j],v,&mid[j]));
    CHECK(!__builtin_add_overflow(rad[j],(U)err,&rad[j]));
    hits[j]++;
    return 0;
}
static inline int lookup(int k){return lut[65536+k];}

static int apply(int n,const byte *h,I x,int64_t lin,int64_t bias){
    static const I base=1000000000000000000LL;
    int sum=0;
    for(int a=0;a<n;a++){CHECK(h[a]<123);sum+=mode[h[a]];}
    CHECK(!sum && absI(x)<((I)1<<95));
    if(n==6){
        byte v[6];memcpy(v,h,6);
        CHECK(!emit(v,x,6*lin,base,6));
    }
    for(int a=0;a<n;a++){
        int i=h[a];
        if(n==7 && i==61){
            byte v[6];
            for(int j=0,l=0;j<n;j++)if(j!=a)v[l++]=h[j];
            CHECK(!emit(v,x,bias,base,1));
        }
        for(int b=0;b<a;b++){
            int j=h[b],p=mode[i]+mode[j];
            int64_t s=q[i],t=q[j];
            byte v[6];
            if(n==6){
                byte stem[4];
                for(int u=0,l=0;u<n;u++)if(u!=a && u!=b)stem[l++]=h[u];
                for(int u=0;u<123;u++){
                    int w=lookup(p-mode[u]);
                    if(w<u)continue;
                    memcpy(v,stem,4);v[4]=u;v[5]=w;
                    CHECK(!emit(v,x,-250*(s+t)*(1+(u!=w)),s*t,0));
                }
            }else if(n==7){
                int u=lookup(p);
                if(u<0)continue;
                for(int m=0,l=0;m<n;m++)if(m!=a && m!=b)v[l++]=h[m];
                v[5]=u;
                /* 2/q_j times (.18 j.u - .412), plus the exchange. */
                int id=(int)(q[u]+s-t-1487)/9000;
                int jd=(int)(q[u]+t-s-1487)/9000;
                CHECK(!emit(v,x,2*((90*jd-206)*s+(90*id-206)*t),s*t,0));
            }else{
                if(!p){
                    CHECK(i+j==122 && s==t);
                    for(int u=0,l=0;u<n;u++)if(u!=a && u!=b)v[l++]=h[u];
                    /* 2/q_i <= 1 for every i. */
                    CHECK(!emit(v,x,(lin*1000LL)/s,base,2));
                }
                for(int c=0;c<b;c++){
                    int k=h[c],u=lookup(p+mode[k]);
                    if(u<0)continue;
                    for(int r=0,l=0;r<n;r++)if(r!=a && r!=b && r!=c)v[l++]=h[r];
                    v[5]=u;
                    CHECK(!emit(v,x,-250000*(s+t+q[k]),s*t*q[k],0));
                }
            }
        }
    }
    return 0;
}
API int initialize(const int32_t* codes,const int32_t* rates,const byte* action){
    CHECK(!index0 && !count && sizeof(I)==16);
    index0=(U*)calloc(1+MASK,sizeof(U));CHECK(index0);
    memcpy(mode,codes,sizeof(mode));memcpy(q,rates,sizeof(q));memcpy(g,action,sizeof(g));
    for(int j=0;j<131073;j++)lut[j]=-1;
    for(int i=0;i<123;i++){
        CHECK(mode[i]>=-13000 && mode[i]<=13000 && q[i]>=1487 && q[i]<=41987);
        lut[65536+mode[i]]=i;
    }
    return 0;
}
API int push6(const byte* rec,int n,int size,int64_t lin,int64_t bias){
    CHECK(index0 && n>=6 && n<=8 && size>0 && llabs(lin)<100000000000000LL && llabs(bias)<2000000000000000LL);
    for(int i=0;i<size;i++){
        I x;memcpy(&x,rec+24*i+8,16);
        int rc=apply(n,rec+24*i,x,lin,bias);
        if(rc)return rc;
    }
    return count;
}
API int dump6(byte *res){
    for(int i=0;i<count;i++){
        memcpy(res+40*i,keys[i],6);memcpy(res+40*i+8,&mid[i],16);
        memcpy(res+40*i+24,&rad[i],8);memcpy(res+40*i+32,&hits[i],8);
        mid[i]=0;rad[i]=0;hits[i]=0;
    }
    return count;
}
API void release6(void){
    free(index0);index0=NULL;count=0;
}
