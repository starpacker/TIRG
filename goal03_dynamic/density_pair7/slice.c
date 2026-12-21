/* Exact damped solve with each possible five-leg context formed once per pass. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef __int128 I;
typedef uint64_t U;
#define TEST(q) do{if(!(q))return -__LINE__;}while(0)
#define MAXN 2361188
#define BMAX (1u<<23)
#define HASH (1u<<24)
#define MASK ((1ULL<<35)-1)
static byte actions[48][123],first[123],*stabs,*orbit;
static U mask[123],*edges,*hash;
static int count,nb,ne,*offset,*rate;
static I *v,*bin;
static unsigned *rounds;
static inline I mag(I x){return x<0?-x:x;}
static U canonical(byte *t,int n,int *stab){
    U keys=0;
    int m=123;
    for(int k=0;k<n;k++){
        int a=first[t[k]];
        if(a<m){keys=0;m=a;}
        if(a==m)keys|=mask[t[k]];
    }
    U best=~0ULL;int ways=0;
    while(keys){
        int idx=__builtin_ctzll(keys);
        keys&=keys-1;
        byte y[7];
        for(int i=0;i<n;i++){
            byte x=actions[idx][t[i]];
            int a=i;
            while(a>0 && y[a-1]>x){y[a]=y[a-1];a--;}
            y[a]=x;
        }
        U u=0;
        for(int k=0;k<n;k++)u=u*128+y[k];
        if(u<best){best=u;ways=0;}
        if(u==best)ways++;
    }
    *stab=ways;
    return best;
}
static int index5(byte *b){
    int stab;
    U word=canonical(b,5,&stab);
    TEST(word<=MASK && stab && !(48%stab));
    int p=(int)((word*11400714819323198485ULL)>>40);
    while(hash[p] && (hash[p]&MASK)!=word)p=(p+1)&(HASH-1);
    if(!hash[p]){
        TEST(nb<(int)BMAX);
        stabs[nb]=stab;
        hash[p]=word+((U)(++nb)<<35);
    }
    return (int)(hash[p]>>35)-1;
}
API int setup7(int n,const byte *all,const int *q,const byte *action){
    TEST(n>0 && n<=MAXN && !count && !hash && !edges);
    count=n;
    hash=calloc(HASH,sizeof(U));
    edges=malloc((size_t)n*21*sizeof(U));
    offset=malloc((n+1)*sizeof(int));rate=malloc(n*sizeof(int));
    stabs=malloc(BMAX);orbit=malloc(n);v=malloc(n*sizeof(I));
    TEST(hash && edges && offset && rate && stabs && orbit && v);
    memcpy(actions,action,sizeof(actions));
    for(int k=0;k<123;k++){
        first[k]=123;mask[k]=0;
        for(int j=0;j<48;j++){
            int t=actions[j][k];TEST(t<123);
            if(t<first[k]){first[k]=t;mask[k]=0;}
            if(t==first[k])mask[k]|=(U)1<<j;
        }
        TEST(q[k]>=1487 && q[k]<=41987);
    }
    for(int i=0;i<n;i++){
        byte h[7];int stab;
        memcpy(h,all+40*i,7);memcpy(&v[i],all+40*i+8,16);
        U raw=0;rate[i]=0;
        for(int j=0;j<7;j++){
            TEST(h[j]<123 && (!j || h[j]>=h[j-1]));
            raw=raw*128+h[j];rate[i]+=q[h[j]];
        }
        TEST(canonical(h,7,&stab)==raw && stab && !(48%stab));
        orbit[i]=48/stab;
        offset[i]=ne;
        int check=0;
        for(int a=0;a<7;){
            int a1=a+1;
            while(a1<7 && h[a1]==h[a])a1++;
            for(int b=a;b<7;){
                int b1=b+1;
                while(b1<7 && h[b1]==h[b])b1++;
                int m=(a==b)?(a1-a)*(a1-a-1)/2:(a1-a)*(b1-b);
                if(m){
                    byte t[5];int p=0;
                    for(int j=0;j<7;j++)if(j!=a && j!=(b==a?b+1:b))t[p++]=h[j];
                    TEST(p==5);
                    int z=index5(t);TEST(z>=0);
                    U entry=(U)z|((U)m<<23)|((U)(a!=b)<<28)|
                        ((U)q[h[a]]<<29)|((U)q[h[b]]<<45);
                    edges[ne++]=entry;
                    check+=m;
                }
                b=b1;
            }
            a=a1;
        }
        TEST(check==21);
    }
    offset[n]=ne;
    free(hash);hash=NULL;
    bin=malloc(nb*sizeof(I));rounds=malloc(nb*sizeof(unsigned));
    TEST(bin && rounds);
    return nb;
}
API int solve7(const byte *all,int64_t lin,int updates,byte *output){
    const I unit=1000000000000000000LL;
    TEST(count>0 && bin && rounds && updates>=0 && updates<=30 && llabs(lin)<100000000000000LL);
    for(int it=0;it<=updates;it++){
        memset(bin,0,nb*sizeof(I));memset(rounds,0,nb*sizeof(unsigned));
        for(int i=0;i<count;i++){
            I x=v[i];TEST(mag(x)<((I)1<<89));
            for(int k=offset[i];k<offset[i+1];k++){
                U e=edges[k];
                int j=e&(BMAX-1),m=(e>>23)&31;
                int64_t s=(e>>29)&65535,t=e>>45;
                I y=x*(125000*(s+t))/(s*t*rate[i]);
                TEST(!__builtin_sub_overflow(bin[j],m*y,&bin[j]));
                rounds[j]+=m;
            }
        }
        for(int i=0;i<count;i++){
            I x=v[i],z=0,g;U err=0,b;
            memcpy(&g,all+40*i+8,16);memcpy(&b,all+40*i+24,8);
            TEST(mag(g)<((I)1<<89));
            for(int k=offset[i];k<offset[i+1];k++){
                U e=edges[k];
                int j=e&(BMAX-1);
                int w=orbit[i]*stabs[j]*(1+((e>>28)&1));
                TEST(mag(bin[j])<((I)1<<109));
                TEST(!__builtin_add_overflow(z,w*bin[j],&z));
                err+=(U)w*rounds[j];
            }
            /* Linear action 3500 * lin * x / (unit * rate). */
            I a=x*3500/rate[i];
            I q=(a/unit)*lin+(a%unit)*lin/unit;
            I r=g+z/48+q-x;
            I fee=b+(err+47)/48+4+mag(a)/unit;
            TEST(mag(r)<((I)1<<115) && fee<((I)1<<63));
            if(it==updates){
                byte *dst=output+40*i;
                U f=(U)fee;
                memcpy(dst,&x,16);memcpy(dst+16,&r,16);memcpy(dst+32,&f,8);
            }else v[i]+=r*99/125;
        }
    }
    return ne;
}
API void close7(void){
    free(hash);free(bin);free(edges);free(rounds);free(orbit);free(stabs);free(offset);free(rate);free(v);
    hash=edges=NULL;bin=v=NULL;rounds=NULL;orbit=stabs=NULL;offset=rate=NULL;
    count=nb=ne=0;
}
