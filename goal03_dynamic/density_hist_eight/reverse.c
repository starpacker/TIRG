#undef NDEBUG
#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned char U;
typedef int64_t I;
typedef __int128 W;
typedef struct { W value,err,absmin; } Row;
typedef struct { uint64_t key; int v[2],e[2]; } Atom;
static Atom *table;
static int mom[123],sing[22001],pair[22001][64][2],n2[22001];
static inline int fact(const U*h,int d){
    int u=1,k=1;
    for(int i=1;i<d;i++){u=h[i]==h[i-1]?u+1:1;k*=u;}
    return k;
}
static inline void insert(U*a,int n,U x){
    int i=n;
    while(i>0&&a[i-1]>x){a[i]=a[i-1];i--;}
    a[i]=x;
}
static inline uint64_t label(const U*h,int n){
    uint64_t m=1;
    for(int i=0;i<n;i++)m=128*m+h[i];
    return m;
}
#define SHIFT 22
#define MASK ((1U<<SHIFT)-1)
static inline Atom* lookup(uint64_t k){
    uint64_t x=k;
    x^=x>>29;
    int r=(x*11400714819323198485ULL)>>(64-SHIFT);
    while(table[r].key&&table[r].key!=k)r=(r+1)&MASK;
    return table+r;
}
static inline void push(Row*answer,int coeff,Atom*A,Atom*B){
    assert(coeff>=1&&coeff<=900);
    for(int t=0;t<2;t++){
        I a=A->v[t],b=B->v[t],x=A->e[t],y=B->e[t];
        I u=llabs(a),v=llabs(b);
        Row*p=answer+t;
        p->value+=(W)coeff*a*b;
        p->err+=(W)coeff*(x*v+y*u+x*y);
        if(u>x&&v>y)p->absmin+=(W)coeff*(u-x)*(v-y);
    }
}
static inline void one(int n,const U*h,Row*answer){
    int same=0;
    for(int i=1;i<n;i++)if(h[i]==h[i-1])same|=1<<i;
    for(int mask=1;mask<(1<<n);mask++){
        if(mask&~(mask<<1)&same)continue;
        int j=__builtin_popcount(mask);
        if(j<n-6||j>n/2)continue;
        U a[6],b[6];int l=0,w=j,p=11000;
        for(int i=0;i<n;i++){
            if((mask>>i)&1){b[--w]=122-h[i];p+=mom[h[i]];}
            else a[l++]=h[i];
        }
        if(p<0||p>22000)continue;
        int m=fact(a,l)*fact(b,j);
        int f=l==j?1:2;
        for(int r=0;r<=6-l;r++){
            int nT=r==2?n2[p]:r==1?(sing[p]>=0):(p==11000);
            for(int t=0;t<nT;t++){
                U x[6],y[6];
                memcpy(x,a,l);memcpy(y,b,j);
                int d=m;
                if(r==2&&pair[p][t][0]==pair[p][t][1])d*=2;
                for(int i=0;i<r;i++){
                    int u=r==2?pair[p][t][i]:sing[p];
                    insert(x,l+i,u);insert(y,j+i,u);
                }
                Atom*A=lookup(label(x,l+r));if(!A->key)continue;
                Atom*B=lookup(label(y,j+r));if(!B->key)continue;
                int product=fact(x,l+r)*fact(y,j+r);
                assert(product%d==0);
                push(answer,f*product/d,A,B);
            }
        }
    }
}
int contract(int num,const U*words,const U*maps,const int*moment,const int*counts,const U**rows,const int**V,const int**E,Row*ans){
    table=calloc(1<<SHIFT,sizeof(Atom));assert(table);
    memset(n2,0,sizeof(n2));
    for(int i=0;i<=22000;i++)sing[i]=-1;
    for(int i=0;i<123;i++){
        mom[i]=moment[i];assert(abs(mom[i])<3200&&moment[122-i]==-mom[i]);
        sing[11000+mom[i]]=i;
        for(int j=i;j<123;j++){
            int p=11000+mom[i]+moment[j],z=n2[p]++;
            assert(z<64);pair[p][z][0]=i;pair[p][z][1]=j;
        }
    }
    int total=0;
    for(int d=1;d<=6;d++)for(int k=0;k<counts[d];k++){
        const U*h=rows[d]+k*d;
        uint64_t key=label(h,d);
        assert(++total<4000000);
        Atom*a=lookup(key);assert(!a->key);a->key=key;
        for(int t=0;t<2;t++){
            a->v[t]=V[t*7+d][k];a->e[t]=E[t*7+d][k];
            assert(abs(a->v[t])<500000000&&a->e[t]>=0&&a->e[t]<1000000);
        }
    }
    for(int k=0;k<num;k++){
        const U*w=words+13*k;
        int n=w[0];assert(n>=7&&n<=12);
        for(int g=0;g<12;g++){
            U h[12];
            for(int j=0;j<n;j++)insert(h,j,maps[123*g+w[j+1]]);
            one(n,h,ans+2*k);
        }
    }
    free(table);
    return 0;
}
