#undef NDEBUG
#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned char U;
typedef int64_t I;
typedef __int128 W;
typedef struct { int v; uint16_t e; U i,j; } V;
typedef struct { W x,e; } Cell;
static int mom[123],idx[22001],C[130][5];
static int counts[7];
static const U *word[7];
static const int *val[7],*rad[7];
static Cell *dst;
static inline int fact(const U*t,int n){
    int m=1,s=1;
    for(int i=1;i<n;i++){s=t[i]==t[i-1]?s+1:1;m*=s;}
    return m;
}
static inline int code(const U*t,int n){
    int a=0;
    for(int i=0;i<n;i++)a+=C[t[i]+i][i+1];
    return a;
}
#define CMP(a,b) {if(a>b){U tmp=a;a=b;b=tmp;}}
static inline Cell* locate(U*h,int n){
    assert(n>=1 && n<=4);
    if(n==4){CMP(h[2],h[3]);CMP(h[0],h[2]);CMP(h[1],h[3]);CMP(h[1],h[2]);}
    else if(n==3){CMP(h[1],h[2]);CMP(h[0],h[1]);}
    int z=code(h,n-1);
    return dst+z+330000*(n-1);
}
static inline void add(Cell*p,I t,I v,I b,I w,I a) {
    p->x+=(W)t*v*w;
    p->e+=(W)t*(llabs(v)*a+llabs(w)*b+b*a);
}
static inline int find(int r,const U*t){
    int l=0,h=counts[r];
    while(l<h){
        int m=(l+h)/2;
        int cmp=memcmp(word[r]+r*m,t,r);
        if(cmp==0)return m;
        if(cmp<0)l=m+1;
        else h=m;
    }
    return -1;
}
static void singles(int d) {
    const U *h=word[d];
    for(int k=0;k<counts[d];k++,h+=d){
        for(int sel=1;sel<(1<<d);sel++){
            int j=__builtin_popcount(sel);
            if(j>4)continue;
            U f[5],g[6],t[6];int p=0,l=0,r=0;
            for(int i=0;i<d;i++){
                if((sel>>i)&1){f[l++]=h[i];p+=mom[h[i]];}
                else t[r++]=h[i];
            }
            int m=fact(t,r);
            if(!p){
                int ix=find(r,t);
                if(ix>=0)add(locate(f,j),2*m,val[d][k],rad[d][k],val[r][ix],rad[r][ix]);
            }
            if(j>3)continue;
            assert(abs(p)<=11000);
            int z=idx[p+11000];
            if(z<0)continue;
            int u=0,y=1;
            while(u<r && t[u]<z){g[u]=t[u];u++;}
            g[u]=z;
            for(;u<r;u++){g[u+1]=t[u];y+=t[u]==z;}
            int ix=j==1?k:find(r+1,g);
            if(ix<0)continue;
            f[j]=122-z;
            if(j==1){CMP(f[0],f[1]);}
            add(locate(f,j+1),m*y*(j==1?1:2),
                 val[d][k],rad[d][k],val[r+1][ix],rad[r+1][ix]);
        }
    }
}
static void pairs(int d) {
    int r=d-2;
    int n=C[122+r][r];
    int *off=calloc(n+1,sizeof(int));assert(off);
    uint8_t *mul=calloc(n,1);assert(mul);
    int num=(d*(d-1)/2)*counts[d];
    assert(num<=40000000);
    V *arr=calloc(num,sizeof(V));assert(arr);
    for(int pass=0;pass<=1;pass++){
        const U *h=word[d];
        for(int k=0;k<counts[d];k++,h+=d){
            assert(rad[d][k]>=0 && rad[d][k]<=65535);
            for(int a=0;a<d;a++)for(int b=a+1;b<d;b++){
                U t[4];int l=0;
                for(int i=0;i<d;i++)if(i!=a&&i!=b)t[l++]=h[i];
                int z=code(t,r);assert(z>=0&&z<n);
                if(!pass){off[z]++;mul[z]=fact(t,r);}
                else arr[--off[z]]=(V){val[d][k],rad[d][k],h[a],h[b]};
            }
        }
        if(!pass){
            for(int i=1;i<=n;i++)off[i]+=off[i-1];
            assert(off[n]==num);
        }
    }
    assert(off[0]==0);
    for(int i=0;i<n;i++){
        for(int j=off[i];j<off[i+1];j++){
            V v=arr[j];
            for(int k=off[i];k<off[i+1];k++){
                V w=arr[k];
                U h[4]={v.i,v.j,122-w.j,122-w.i};
                add(locate(h,4),mul[i],v.v,v.e,w.v,w.e);
            }
        }
    }
    free(off);free(mul);free(arr);
}
int solve(const int*moment,const int*N,const U**Wrd,const int**Vls,const int**Ers,Cell*result){
    for(int z=0;z<22001;z++)idx[z]=-1;
    for(int i=0;i<123;i++){
        mom[i]=moment[i];assert(abs(mom[i])<3500&&moment[122-i]==-mom[i]);
        idx[11000+mom[i]]=i;
    }
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    dst=result;
    for(int i=0;i<=6;i++){
        counts[i]=N[i];assert(N[i]>0&&N[i]<2700000);
        word[i]=Wrd[i];val[i]=Vls[i];rad[i]=Ers[i];
        for(int j=0;j<N[i];j++){
            int p=0;const U *x=word[i]+i*j;
            for(int t=0;t<i;t++){assert(x[t]<123);p+=mom[x[t]];}
            assert(!p && (!j||memcmp(x-i,x,i)<0));
            assert(abs(val[i][j])<500000000&&rad[i][j]>=0&&rad[i][j]<1000000);
        }
        if(i)singles(i);
        if(i>=2)pairs(i);
    }
    return 0;
}
