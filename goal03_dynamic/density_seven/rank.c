/* Propagate corrected ranks six to eight into one seventh Hermite rank. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint8_t byte;
typedef __int128 I;
typedef uint64_t U;
#define TEST(x) do{if(!(x))return -__LINE__;}while(0)
#define CAP 2361188
#define SLOTS (1u<<23)
static struct { U key,e,h; I y; } *table;
static int *pointer;
static int size;
static byte actions[48][123],first[123];
static U moves[123];
static int w[123],q[123],lut[131073];
static inline int label(int raw){return lut[65536+raw];}
static inline U canonical(const byte v[7]){
    int a=first[v[0]];
    U possible=moves[v[0]];
    for(int i=1;i<7;i++){
        int b=first[v[i]];
        if(a>b){a=b;possible=moves[v[i]];}
        else if(a==b)possible|=moves[v[i]];
    }
    U best=UINT64_MAX;
    while(possible){
        int j=__builtin_ctzll(possible);
        possible&=possible-1;
        byte t[7];
        for(int k=0;k<7;k++){
            byte x=actions[j][v[k]];
            int l=k;
            while(l>0 && t[l-1]>x){t[l]=t[l-1];--l;}
            t[l]=x;
        }
        U key=0;
        for(int i=0;i<7;i++)key=key*128+t[i];
        if(key<best)best=key;
    }
    return best;
}
static inline I magnitude(I x){return x<0?-x:x;}
static int term(byte v[7],I x,I a,I b,int approx){
    TEST(0<b && b<((I)1<<62) && magnitude(a)<4*b);
    U key=canonical(v);
    TEST(key<((U)1<<49));
    int p=(key*11400714819323198485ULL)>>41;
    while(pointer[p] && table[pointer[p]-1].key!=key)p=(p+1)&(SLOTS-1);
    if(!pointer[p]){
        TEST(size<CAP);
        table[size].key=key;
        pointer[p]=++size;
    }
    int id=pointer[p]-1;
    I result=(x/b)*a+((x%b)*a)/b;
    I err=1+(2*magnitude(a)+b-1)/b;
    if(approx)err+=approx*(1+(magnitude(x)+2)/1000000000000000000LL);
    TEST(err<((I)1<<62));
    TEST(!__builtin_add_overflow(table[id].y,result,&table[id].y));
    TEST(!__builtin_add_overflow(table[id].e,(U)err,&table[id].e));
    table[id].h++;
    return 0;
}
API int first7(const int32_t *codes,const int32_t *rates,const byte *perms){
    TEST(!size && !pointer && !table);
    pointer=calloc(SLOTS,sizeof(int));
    table=calloc(CAP,sizeof(*table));
    TEST(pointer && table);
    memcpy(w,codes,sizeof(w));memcpy(q,rates,sizeof(q));memcpy(actions,perms,sizeof(actions));
    for(int i=0;i<131073;i++)lut[i]=-1;
    for(int i=0;i<123;i++){
        TEST(abs(w[i])<=13000 && 1487<=q[i] && q[i]<=41987);
        lut[65536+w[i]]=i;
        first[i]=123;moves[i]=0;
        for(int j=0;j<48;j++){
            byte u=actions[j][i];
            TEST(u<123);
            if(first[i]>u){first[i]=u;moves[i]=0;}
            if(first[i]==u)moves[i]|=(U)1<<j;
        }
    }
    return 0;
}
static int update(const byte *h,int n,I x,int64_t lin,int64_t bias){
    byte v[7];
    int sum=0;
    for(int a=0;a<n;a++){TEST(h[a]<123);sum+=w[h[a]];}
    TEST(!sum && magnitude(x)<((I)1<<95));
    if(n==7)TEST(term((byte*)h,x,7*lin,1000000000000000000LL,7)==0);
    for(int a=0;a<n;a++){
        int i=h[a];
        if(n==6){
            for(int k=0,r=0;k<6;k++)if(k!=a)v[r++]=h[k];
            for(int j=0;j<123;j++){
                int u=label(w[i]-w[j]);
                if(u<j)continue;
                v[5]=j;v[6]=u;
                int dot=(q[i]+1487-q[j]-q[u])/9000;
                TEST(term(v,x,(1+(u!=j))*(-90*dot-206),500,0)==0);
            }
            continue;
        }
        if(n==8 && i==61){
            for(int k=0,r=0;k<n;k++)if(k!=a)v[r++]=h[k];
            TEST(term(v,x,bias,1000000000000000000LL,1)==0);
        }
        for(int b=0;b<a;b++){
            int j=h[b],p=w[i]+w[j];
            int64_t s=q[i],t=q[j];
            if(n==7){
                for(int k=0,r=0;k<7;k++)if(k!=a && k!=b)v[r++]=h[k];
                for(int k=0;k<123;k++){
                    int u=label(p-w[k]);
                    if(u<k)continue;
                    v[5]=k;v[6]=u;
                    TEST(term(v,x,-250*(s+t)*(1+(k!=u)),s*t,0)==0);
                }
            }else{
                int u=label(p);
                if(u<0)continue;
                for(int k=0,r=0;k<8;k++)if(k!=a && k!=b)v[r++]=h[k];
                v[6]=u;
                int dot1=(q[u]+s-t-1487)/9000;
                int dot2=(q[u]+t-s-1487)/9000;
                TEST(term(v,x,2*((90*dot2-206)*s+(90*dot1-206)*t),s*t,0)==0);
            }
        }
    }
    return 0;
}
API int apply7(const byte *records,int n,int count,int64_t lin,int64_t bias){
    TEST(table && pointer && 6<=n && n<=8 && count>0 && count<3000000);
    TEST(llabs(lin)<100000000000000LL && llabs(bias)<2000000000000000LL);
    for(int r=0;r<count;r++){
        I z;memcpy(&z,records+24*r+8,16);
        int t=update(records+24*r,n,z,lin,bias);
        if(t)return t;
    }
    return size;
}
API int block7(int offset,int count,byte *buf){
    TEST(0<=offset && count>0 && offset+count<=size);
    for(int j=0;j<count;j++){
        int i=offset+j;
        U k=table[i].key;
        for(int a=6;a>=0;a--){buf[j*40+a]=k&127;k>>=7;}
        buf[40*j+7]=0;
        memcpy(buf+40*j+8,&table[i].y,16);
        memcpy(buf+40*j+24,&table[i].e,8);
        memcpy(buf+40*j+32,&table[i].h,8);
    }
    return size;
}
API void done7(void){free(table);free(pointer);table=NULL;pointer=NULL;size=0;}
