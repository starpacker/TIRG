/* Seven-body stationary transfer to all orbits of ranks 3,4,5. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef __int128 I;
typedef uint64_t U;
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
#define CAP 11581
#define N (1u<<20)
#define MASK (N-1)
#define W ((1ULL<<36)-1)
static U tab[N],counts[CAP][2],edges[4];
static int nr;
static int code[123],Q[123],id[131073];
static byte maps[48][123],keys[CAP][6];
static I accum[CAP][2];
static U key(byte *v,int d){
    for(int i=1;i<d;i++){
        byte b=v[i];int j=i;
        while(j&&v[j-1]>b){v[j]=v[j-1];--j;}
        v[j]=b;
    }
    U u=1;
    for(int i=0;i<d;i++)u=(u<<7)|v[i];
    return u;
}
static uint32_t find(U k){
    uint32_t i=(k*11400714819323198485ULL)>>44;
    while(tab[i] && (tab[i]&W)!=k)i=(i+1)&MASK;
    return i;
}
static int tag(byte *v,int d){
    U k=key(v,d),a=tab[find(k)];
    if(a)return (int)(a>>36)-1;
    CHECK(nr<CAP && d>=3 && d<=5);
    int s=nr++;
    U best=k;
    for(int m=0;m<48;m++){
        byte z[5];
        for(int j=0;j<d;j++)z[j]=maps[m][v[j]];
        U w=key(z,d);
        if(w<best)best=w;
        uint32_t i=find(w);
        U label=w+((U)(s+1)<<36);
        CHECK(!tab[i]||tab[i]==label);
        tab[i]=label;
    }
    keys[s][0]=d;
    for(int i=d;i;i--){keys[s][i]=best&127;best>>=7;}
    CHECK(best==1);
    return s;
}
static I ratio(I x,I a,I b){
    return (x/b)*a+((x%b)*a)/b;
}
static int emit(byte *v,int d,int branch,I x,I a,I b,I scale,I den){
    CHECK(b>0 && b<((I)1<<62) && a<6*b && a>-6*b);
    CHECK(den>scale && den<((I)1<<62));
    int j=tag(v,d);CHECK(j>=0);
    I value=ratio(ratio(x,a,b),scale,den);
    int c=branch==0;
    CHECK(!__builtin_add_overflow(accum[j][c],value,&accum[j][c]));
    counts[j][c]++;edges[branch]++;
    return 0;
}
static int one(const byte *h,I val){
    CHECK(val<((I)1<<89) && val>-((I)1<<89));
    I x=val*10000000000LL;
    int total=0,p=0;
    for(int i=0;i<7;i++){
        CHECK(h[i]<123&&(!i||h[i-1]<=h[i]));
        total+=Q[h[i]];p+=code[h[i]];
    }
    CHECK(p==0);
    if(!val)return 0;
    for(int i=1;i<7;i++)for(int j=0;j<i;j++){
        int a=h[i],b=h[j],r=code[a]+code[b];
        int64_t f=Q[a],g=Q[b];
        if(!r){
            byte v[5];
            for(int j0=0,n=0;j0<7;j0++)if(j0!=i&&j0!=j)v[n++]=h[j0];
            CHECK(!emit(v,5,0,x,f+g,total,250000,f*g));
        }
        for(int l=0;l<j;l++){
            int c=h[l],s=r+code[c],v=id[65536+s];
            if(v<0)continue;
            int64_t t=Q[c],u=f+g+t,den=f*g*t;
            byte z[5];
            for(int j0=0,n=0;j0<7;j0++)if(j0!=i&&j0!=j&&j0!=l)z[n++]=h[j0];
            if(!s){
                int64_t y=u*(u-22087)-2*(f*f+g*g+t*t);
                CHECK(!emit(z,4,1,x,y,25000LL*total,125000000,den));
                byte w[3]={(byte)c,(byte)b,(byte)a};
                int64_t d0=(int64_t)Q[z[0]]*Q[z[1]]*Q[z[2]]*Q[z[3]];
                CHECK(!emit(w,3,2,x,u-total,total,62500000000LL,d0));
            }
            z[4]=(byte)v;
            CHECK(!emit(z,5,3,x,-u,total,125000000,den));
        }
    }
    return 0;
}
API int transfer(const byte *data,const byte *ans,int n,const int32_t *m,const int32_t *q,const byte *act,byte *out,U *hits){
    CHECK(n>0 && n<=2361188 && sizeof(I)==16);
    memset(tab,0,sizeof(tab));memset(edges,0,sizeof(edges));memset(keys,0,sizeof(keys));
    memset(counts,0,sizeof(counts));memset(accum,0,sizeof(accum));nr=0;
    memcpy(maps,act,sizeof(maps));memcpy(code,m,sizeof(code));memcpy(Q,q,sizeof(Q));
    for(int i=0;i<131073;i++)id[i]=-1;
    for(int i=0;i<123;i++){
        CHECK(Q[i]>=1487 && Q[i]<=41987 && code[i]>=-13000 && code[i]<=13000);
        id[65536+code[i]]=i;
        for(int k=0;k<48;k++)CHECK(maps[k][i]<123);
    }
    for(int i=0;i<n;i++){
        I x;
        memcpy(&x,ans+40*i,16);
        int rc=one(data+40*i,x);
        if(rc)return rc;
    }
    for(int i=0;i<nr;i++){
        byte *dst=out+56*i;
        memcpy(dst,keys[i],6);memcpy(dst+8,accum[i],32);memcpy(dst+40,counts[i],16);
    }
    memcpy(hits,edges,sizeof(edges));
    return nr;
}
