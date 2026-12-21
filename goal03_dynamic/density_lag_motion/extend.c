/* Extension of the upstream force routine. The hash of a complete zero-momentum
   word stores the sorted free slots, the last slot is unique. */
#undef NDEBUG
#include <assert.h>
typedef struct {I lo,hi;byte z[5],l;int next;} Entry;
typedef struct {Big lo,hi;} Interval;
static Entry *pool2;
static Interval *dst;
static U *ranktab;
#define NR 262144
#define RU 131072
static U tags2[RU];
static int heads2[RU][6];
static U calls[8];
static inline U mash(U x){x*=11400714819323198485ULL; x^=x>>29; x*=0xc2b2ae3d27d4eb4fULL;return x;}
static int slot(U h) {
  int i=mash(h)>>47;
  while(tags2[i]&&tags2[i]!=h)i=(i+1)&131071;
  return i;
}
API void configure(const Entry *z,const U *keys,int n,Interval *cells){
    memset(tags2,0,sizeof(tags2));memset(heads2,0,sizeof(heads2));memset(calls,0,sizeof(calls));
    dst=cells;
    free(pool2);
    pool2=calloc(n+1,sizeof(Entry));assert(pool2&&n<100000&&sizeof(Entry)==32);
    for(int j=0;j<n;j++) {
        U key=keys[j];int i=slot(key);tags2[i]=key;
        Entry v=z[j];assert(v.l<=5&&v.lo<=v.hi&&v.lo>=-INF&&v.hi<=INF);
        v.next=heads2[i][v.l];heads2[i][v.l]=j+1;pool2[j+1]=v;
    }
}
#define MAPMASK ((1u<<24)-1)
static inline U *address(const byte *a,int r){
    U key=1;
    for(int j=0;j<r-1;j++)key=(key<<7)+a[j];
    int i=(int)(mash(key)>>40);
    while(ranktab[i]&&(ranktab[i]>>18)!=key)i=(i+1)&MAPMASK;
    return ranktab+i;
}
API U setup_rank(int n,const byte* words,const byte* orbit,const byte* acts,const int* mode){
    ranktab=calloc(MAPMASK+1,sizeof(U));assert(ranktab&&n<NR);
    U total=0;
    for(int i=1;i<n;i++) {
        const byte *h=words+6*i;
        int len=0,r=0;
        while(len<6&&h[len]<123)len++;
        assert(len>=1);
        for(int w=0;w<48;w++){
            int m=0;byte x[6];
            for(int j=0;j<len;j++){
                int p=acts[w*123+h[j]]; m+=mode[p];int l=j;
                while(l&&x[l-1]>p){x[l]=x[l-1];l--;}
                x[l]=p;
            }
            assert(m==0);U *v=address(x,len);
            if(!*v){
                U key=1;
                for(int k=0;k<len-1;k++)key=(key<<7)+x[k];
                *v=(key<<18)+i;r++;
            } else assert((*v&(NR-1))==i);
        }
        assert(orbit[i]==r);total+=r;
    }
    return total;
}
static void addprod(int d,const int *h,I lower,I upper) {
    for(int mask=0;mask<(1<<d);mask++){
        int b=d-__builtin_popcount((unsigned)mask);
        if(b>6||b+5<d)continue;
        U key=1;byte v[7];int y=0;
        for(int j=d-1;j>=0;j--){
           if((mask>>j)&1)key=(key<<7)+h[j];else v[y++]=h[j];
        }
        int a=slot(key);if(tags2[a]!=key)continue;
        for(int k=0;k<=5&&k+b<=6;k++)for(int l=heads2[a][k];l;l=pool2[l].next){
            Entry *e=pool2+l;int rank=b+k;
            byte word[6];int i=0,j=0;
            while(i<b||j<k) {
                int pos=i+j;
                if(j==k||(i<b&&v[i]<e->z[j]))word[pos]=v[i++];else word[pos]=e->z[j++];
            }
            int id=rank?*address(word,rank)&(NR-1):0;
            assert(!rank||id);
            Big a1=(Big)e->lo*lower,a2=(Big)e->lo*upper,a3=(Big)e->hi*lower,a4=(Big)e->hi*upper;
            Big lo=a1<a2?a1:a2,hi=a1>a2?a1:a2;
            if(lo>a3)lo=a3;if(lo>a4)lo=a4;if(hi<a3)hi=a3;if(hi<a4)hi=a4;
            assert(!__builtin_add_overflow(dst[id].lo,lo,&dst[id].lo));
            assert(!__builtin_add_overflow(dst[id].hi,hi,&dst[id].hi));
            calls[rank]++;
        }
    }
}
API void counts(U* x){memcpy(x,calls,8*sizeof(U));}
API void finish(){free(pool2);free(ranktab);}
