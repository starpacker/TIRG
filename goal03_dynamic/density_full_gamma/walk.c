/* Three Wick drift insertions. Actual, unsymmetrized mode labels.
   Formal scalar factors and covariances are encoded in exponent vectors. */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define CHECK(z) do {if(!(z))return -__LINE__;}while(0)
typedef unsigned char B;
typedef uint64_t U;
typedef __int128 I;
enum{BASE=16384,SIZE=32768,M=123,Q=1<<19,MAP=1<<20,OUT=1<<21};
typedef struct{ B v[3],n; int p,h,den;} Small;
static Small all[340000];
static int links[340000],heads[4][SIZE],end[4],id[SIZE],N;
static int V[M][3],K[M],sp[M],sym[M],lmode,mid;
static B middle[3];
static const int fac[4]={1,1,2,6};
typedef struct{ U key; int link,rate,coeff,cov; } Back;
static Back rev[Q];static int map[MAP],num;
static U keys[OUT];static I vals[OUT];
static U counts[8];
static inline int cnt(const B*x,int n,int k){
    int m=0;for(int j=0;j<n;j++)m+=x[j]==k;
    return m;
}
static inline int insert(B*x,int n,B k){
    int i=n;while(i && x[i-1]>k){x[i]=x[i-1];i--;}x[i]=k;
    return n+1;
}
static inline int mul(const B*x,int n){
    int t=1,v=1;for(int j=1;j<n;j++){t=x[j]==x[j-1]?t+1:1;v*=t;}
    return v;
}
static int fill(B*x,int a,int n,int k,int p,int c){
    if(a==n){
        CHECK(N<340000 && p>=-BASE && p<BASE);
        Small*r=all+N;r->n=n;r->p=p;r->h=c;r->den=mul(x,n);
        memcpy(r->v,x,n);links[N]=heads[n][BASE+p];heads[n][BASE+p]=N++;
        return 0;
    }
    for(int i=k;i<M;i++){
        x[a]=i;CHECK(!fill(x,a+1,n,i,p+sp[i],c+sym[i]));
    }
    return 0;
}
API int setup(const int*x){
    memset(id,-1,sizeof(id));memset(heads,-1,sizeof(heads));N=0;
    for(int i=0;i<M;i++){
        int t=0;for(int j=0;j<3;j++){V[i][j]=x[i*3+j];t+=V[i][j]*V[i][j];}
        CHECK(t<=9);K[i]=t;sp[i]=V[i][0]+32*V[i][1]+1024*V[i][2];
        CHECK(id[BASE+sp[i]]<0);id[BASE+sp[i]]=i;
        int f=1;for(int j=0;j<t;j++)f*=6;sym[i]=f;
    }
    for(int i=0;i<M;i++)CHECK(sp[i]+sp[122-i]==0);
    for(int n=0;n<=3;n++){ B v[3];CHECK(!fill(v,0,n,0,0,0));end[n]=N; }
    return 0;
}
static inline int force(const B*c,int nc,const B*u,int nu,int *cov){
    int n=nc+nu;
    if(n==3)return -250;
    if(n==2){
        int a=nc?122-c[0]:u[0], b=nc==2?122-c[1]:u[nu-1];
        int d=0;for(int j=0;j<3;j++)d+=V[a][j]*V[b][j];
        return -270*d-618;
    }
    *cov+=(n?4:1)<<26;
    return 1500;
}
static inline int rate(const B*h,int n){
    int s=0;for(int j=0;j<n;j++)s+=K[h[j]];return n+8*s;
}
static inline U word(const B*h,int n){
    U key=1;for(int i=0;i<n;i++)key=(key<<7)+h[i];return key;
}
static inline int slot(U key){return (key*11400714819323198485ULL)>>(64-20);}
static int reverse_m(const B*h,int n,int m,int t,int v,int c){
    if(!m){
        if(n<1||n>7)return 0;
        CHECK(num+1<Q);
        U key=word(h,n);int s=slot(key);
        rev[++num]=(Back){key,map[s],t,v,c};map[s]=num;
        return 0;
    }
    int x=middle[m-1];B w[10];memcpy(w,h,n);
    for(int j=0;j<n;j++)if(h[j]==x){
        memmove(w+j,h+j+1,n-j-1);
        CHECK(!reverse_m(w,n-1,m-1,t,v,c));
        memcpy(w,h,n);break;
    }
    if(n<7+m){
        int b=122-x;insert(w,n,b);
        CHECK(!reverse_m(w,n+1,m-1,t,v*cnt(w,n+1,b),c+sym[x]));
    }
    return 0;
}
static int reverse_d(const B*z,int n){
    num=0;memset(map,0,sizeof(map));
    for(int mask=0;mask<1<<n;mask++){
        int j=0,a=0,p=0;
        B u[3],w[10];
        int repeated=0;
        for(int i=0;i<n;i++){
            if((1<<i)&mask){
                if(i&&z[i]==z[i-1]&&!(mask&(1<<(i-1))))repeated=1;
                u[j++]=z[i];p+=sp[z[i]];
            }else w[a++]=z[i];
        }
        if(repeated)continue;
        int d=mul(u,j);
        for(int k=0;k<end[3-j];k++){
            Small*r=all+k;
            int x=id[BASE+p-r->p];if(x<0)continue;
            int nc=r->n;
            B h[10];memcpy(h,w,a);
            for(int i=0;i<nc;i++)insert(h,a+i,r->v[i]);
            int m=a+nc;
            int f=mul(h,m)/(mul(w,a)*r->den);
            f*=1+cnt(h,m,x);
            insert(h,m,x);
            int c=r->h;
            int v=f*(fac[nc+j]/d)*force(r->v,nc,u,j,&c);
            CHECK(!reverse_m(h,m+1,lmode==2?mid:0,rate(h,m+1),v,c));
        }
    }
    counts[0]=num;
    return 0;
}
static inline int finish(const B*h,int n,int q1,int q2,int64_t amp,int c){
    U tag=word(h,n);
    counts[2]++;
    for(int i=map[slot(tag)];i;i=rev[i].link){
        Back*p=rev+i;
        if(p->key!=tag)continue;
        counts[3]++;
        int y=lmode==1?q2:rate(h,n);
        int z=lmode?p->rate:0;
        int d=c+p->cov;
        U key=(U)q1+((U)y<<9)+((U)z<<18)+((U)d<<27);
        unsigned s=(key*11400714819323198485ULL)>>(64-21);
        while(keys[s] && keys[s]!=key)s=(s+1)&(OUT-1);
        if(!keys[s]){keys[s]=key;CHECK(++counts[4]<(OUT*4)/5);}
        CHECK(!__builtin_add_overflow(vals[s],(I)amp*p->coeff,&vals[s]));
    }
    return 0;
}
static int forward_m(const B*h,int n,int j,int q1,int amp,int c);
static int drift(const B*h,int n,int stage,int q1,int64_t amp,int cv){
    int q2=rate(h,n);
    for(int b=0;b<n;b++){
        int x=h[b];
        for(int mask=0;mask<1<<(n-1);mask++){
            int nc=__builtin_popcount(mask);if(nc>3)continue;
            B old[8],C[3];int p=sp[x],a=0,j=0,c=cv;
            for(int i=0;i<n-1;i++){
                B s=h[i+(i>=b)];
                if(mask&(1<<i)){C[j++]=s;c+=sym[s];p+=sp[s];}
                else old[a++]=s;
            }
            CHECK(p>=-BASE && p<BASE);
            for(int nu=0;nu<=3-nc;nu++){
                for(int r=heads[nu][BASE+p];r>=0;r=links[r]){
                    Small*e=all+r;
                    B w[8];memcpy(w,old,a);
                    for(int i=0;i<nu;i++)insert(w,a+i,e->v[i]);
                    int c0=c,v=(fac[nc+nu]/e->den)*force(C,nc,e->v,nu,&c0);
                    if(stage==1){
                        counts[1]++;
                        CHECK(!forward_m(w,a+nu,0,rate(w,a+nu),v,c0));
                    }else CHECK(!finish(w,a+nu,q1,q2,amp*v,c0));
                }
            }
        }
    }
    return 0;
}
static int forward_m(const B*h,int n,int j,int q1,int amp,int c){
    if(lmode!=1 || j==mid)return drift(h,n,2,q1,amp,c);
    B w[8]; int x=middle[j],k=cnt(h,n,122-x);
    if(k){
        int a=0;
        for(int i=0;i<n;i++)if(h[i]!=122-x||a<i)w[a++]=h[i];
        CHECK(!forward_m(w,n-1,j+1,q1,amp*k,c+sym[x]));
    }
    memcpy(w,h,n);insert(w,n,x);
    return forward_m(w,n+1,j+1,q1,amp,c);
}
API int walk(const B*E,int a,const B*T,int b,const B*J,int m,int mode,U*stats){
    CHECK(1<=a && 1<=b && a+b+m==4 && mode>=0 && mode<=2 && ((!m)==(!mode)));
    memset(keys,0,sizeof(keys));memset(vals,0,sizeof(vals));memset(counts,0,sizeof(counts));
    mid=m;memcpy(middle,J,m);lmode=mode;
    B z[3];for(int j=0;j<a;j++)z[j]=122-E[a-1-j];
    CHECK(!reverse_d(z,a));CHECK(!drift(T,b,1,0,1,0));
    memcpy(stats,counts,sizeof(counts));
    return 0;
}
API int get(U*tab,B*coef,int size){
    int n=0;
    for(int i=0;i<OUT;i++)if(keys[i] && vals[i]){
        CHECK(n<size);tab[n]=keys[i];memcpy(coef+16*n,&vals[i],16);n++;
    }
    return n;
}
