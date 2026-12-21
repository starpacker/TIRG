/* Floating low projection after one Hodge correction. No trajectory generation. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef uint64_t U;
typedef struct {byte n,r,h[6]; double v,w;} Row;
typedef struct {byte h[3],z;double q;} Triple;
#define MASK ((1<<20)-1)
#define CHECK(x) do {if (!(x))return -__LINE__;}while(0)
#define COLUMNS 11593
static U keys[MASK+1];static int index0[MASK+1];
static int mode[123],lut[131073];
static double q[123];
static int failure;
static U pack(const byte *h,int n){
    byte t[6];U out=1;
    for(int i=0;i<n;i++){
        int j=i;
        while(j&&t[j-1]>h[i]){t[j]=t[j-1];--j;}
        t[j]=h[i];
    }
    for(int i=0;i<n;i++)out=128*out+t[i];
    return out;
}
static int location(U key){
    int i=(int)((key*11400714819323198485ULL)>>44);
    while(keys[i]&&keys[i]!=key)i=(i+1)&MASK;
    return i;
}
static int modeid(int p){return p < -65536 || p>65536 ? -1:lut[p+65536];}
static int idx(const byte* h,int n){
    U k=pack(h,n);
    int i=location(k);
    if(!keys[i])failure=1;
    return index0[i];
}
API int init(const int *pos,const int *rate,const byte* maps,const byte *cols){
    CHECK(sizeof(Row)==24);
    memset(keys,0,sizeof(keys));memset(lut,255,sizeof(lut));
    for(int i=0;i<123;i++){mode[i]=pos[i];q[i]=rate[i]/500.;lut[mode[i]+65536]=i;}
    for(int i=0;i<COLUMNS;i++){
        int n=cols[6*i];CHECK(n<=5);
        for(int a=0;a<48;a++){
            byte H[6];
            for(int j=0;j<n;j++)H[j]=maps[a*123+cols[6*i+1+j]];
            U key=pack(H,n);int loc=location(key);
            CHECK(!keys[loc]||index0[loc]==i);
            keys[loc]=key;index0[loc]=i;
        }
    }
    return 0;
}
static int partner[123];
static double amp[123];
static inline void emit(const byte *b,int d,double x,double *out){
    byte h[7];
    if(d<=3){
        memcpy(h,b,d);
        for(int i=0;i<123;i++)if(partner[i]>=i){
            h[d]=122-i;h[d+1]=122-partner[i];
            out[idx(h,d+2)]+=x*amp[i]*(partner[i]==i ? 1 : 2);
        }
    }
    if(d<=5){
        for(int i=0;i<d;i++)if(partner[b[i]]>=0){
            int j=0;
            for(int l=0;l<d;l++)if(l!=i)h[j++]=b[l];
            h[j]=122-partner[b[i]];
            out[idx(h,d)]+=2*x*amp[b[i]]/q[b[i]];
        }
    }
    for(int i=0;i+1<d;i++){
        int p=partner[b[i]];if(p<0)continue;
        for(int l=i+1;l<d;l++)if(b[l]==p){
            int j=0;
            for(int a=0;a<d;a++)if(a!=i&&a!=l)h[j++]=b[a];
            out[idx(h,d-2)]+=2*x*amp[b[i]]/(q[b[i]]*q[p]);
        }
    }
}
API int run(int j,const Row *rows,int count,double *output){
    CHECK(j>=0&&j<123);
    failure=0;
    Triple *pool=calloc(330000,sizeof(*pool));
    CHECK(pool);
    int begin[124]={0};int np=0;
    for(int i=0;i<123;i++){
        int k=partner[i]=modeid(mode[j]-mode[i]);
        if(k>=0)amp[i]=((q[i]-q[j])*q[i]+(q[k]-q[j])*q[k])/(50.*(q[i]+q[j]+q[k]));
        begin[i]=np;
        for(int a=0;a<123;a++)for(int b=a;b<123;b++){
            int t=modeid(mode[i]-mode[a]-mode[b]);if(t<b)continue;
            CHECK(np<330000);Triple *s=pool+np++;
            s->h[0]=a;s->h[1]=b;s->h[2]=t;
            s->q=q[a]+q[b]+q[t];
            s->z=(a==t)?1:(a==b||b==t)?3:6;
        }
    }
    begin[123]=np;
    for(int i=0;i<count;i++){
        Row x=rows[i];
        int n=x.n,m=x.r,d=n+m;byte h[7];
        CHECK(n<=5&&d<=7);
        if(x.v==0. && x.w==0.)continue;
        double *a=output+d*COLUMNS;
        int rem=mode[j];
        for(int u=0;u<n;u++)rem-=mode[h[u]=x.h[u]];
        if(m==0){
            CHECK(rem==0);emit(h,d,x.v,a);
        }else if(m==2){
            for(int k=0;k<123;k++){
                int b=modeid(rem-mode[k]);if(b<k)continue;
                h[n]=k;h[n+1]=b;
                emit(h,d,(k==b?1:2)*(x.v+x.w*(q[k]+q[b])),a);
            }
        }else{
            CHECK(m==3&&x.w==0.);int t=modeid(rem);CHECK(t>=0);
            for(int u=begin[t];u<begin[t+1];u++){
                memcpy(h+n,pool[u].h,3);emit(h,d,x.v*pool[u].z,a);
            }
        }
        CHECK(!failure);
    }
    free(pool);
    return 0;
}
