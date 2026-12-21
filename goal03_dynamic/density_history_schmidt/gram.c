#undef NDEBUG
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#if defined(NDEBUG)
#error assertions required
#endif
typedef uint64_t u64;
typedef __uint128_t u128;
static int C[130][5];
static inline int fact(const unsigned char *h,int d){
    int u=1,w=1;for(int i=1;i<d;i++){u=h[i]==h[i-1]?u+1:1; w*=u;}return w;
}
static inline int code(const unsigned char *a,int r){
    int z=0;for(int i=0;i<r;i++)z+=C[a[i]+i][i+1];return z;
}
#define P 22001
/* Compute each momentum block of tr[(M M*)^2]. Coordinates are sorted
   multiplicity classes. The displayed M has no 1/sqrt(d! choose(d,r)) factor. */
int purity(int n,int d,int r,const unsigned char*H,const u64 *V,const int *mom,u64 *out) {
    assert(d>=4 && d<=6 && r>=2 && r<=d/2 && n>0 && n<10000000);
    int b=d-r;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];
    }
    int nr=C[122+r][r],nc=C[122+b][b];
    int s=0; unsigned char A[20][6],B[20][6],skip[20];
    for(int c=0;c<(1<<d);c++)if(__builtin_popcount(c)==r){
        int u=0,v=0;
        for(int i=0;i<d;i++){if(c&(1<<i))A[s][u++]=i;else B[s][v++]=i;}
        skip[s]=c&~(c<<1);s++;
    }
    assert(s==C[d][r]);
#define ALLOC(var,n,type) type *var=calloc((n),sizeof(type));assert(var)
    ALLOC(off,nc+1,int); ALLOC(next,nc,int); ALLOC(head,P,int); ALLOC(row,nr,int);
    ALLOC(num,P,int); ALLOC(mask,nc,uint8_t);
    ALLOC(am,nr,uint8_t); ALLOC(ap,nr,int);
    u64 total=0;
    uint32_t *val=NULL;
    uint16_t *pos=NULL;
    for(int pass=0;pass<=1;pass++){
        for(int k=0;k<n;k++) {
            const unsigned char *h=H+(size_t)d*k;
            int same=0;
            for(int i=0;i<d;i++){assert(h[i]<123);if(i){assert(h[i-1]<=h[i]);if(h[i]==h[i-1])same|=1<<i;}}
            int m=fact(h,d);
            assert(V[k]<(1ULL<<24));
            if(!V[k])continue;
            if(!pass){u128 z=(u128)V[k]*V[k]*m*s;assert(z<=UINT64_MAX-total);total+=(u64)z;}
            for(int j=0;j<s;j++){
                if(skip[j]&same)continue;
                unsigned char ar[4],br[4];
                for(int i=0;i<b;i++)br[i]=h[B[j][i]];
                int v=code(br,b);assert(v>=0&&v<nc);
                int p=11000;for(int i=0;i<r;i++){ar[i]=h[A[j][i]];p+=mom[ar[i]];}
                assert(p>=0&&p<P);
                int a=code(ar,r);
                if(!pass){
                    assert(a>=0&&a<nr);
                    if(!row[a]){row[a]=++num[p];ap[a]=p;am[a]=fact(ar,r);}
                    else assert(ap[a]==p);
                    if(!off[v]){next[v]=head[p];head[p]=v+1;mask[v]=fact(br,b);}
                    ++off[v];
                }else{
                    int i=--off[v];assert(i>=0&&i<off[nc]);
                    int g=mask[v]*am[a];assert(g>0&&m%g==0);
                    u64 y=(m/g)*V[k];assert(y<=UINT32_MAX);
                    val[i]=(uint32_t)y;pos[i]=(uint16_t)(row[a]-1);
                }
            }
        }
        if(!pass){
            for(int i=1;i<=nc;i++)off[i]+=off[i-1];
            assert(off[nc]<=n*s);
            val=calloc(off[nc],sizeof(uint32_t));pos=calloc(off[nc],sizeof(uint16_t));
            assert(val&&pos);
        }
    }
    /* off[v] now points to the start. num[p] counts distinct columns A. */
    int width=0,tot=0;
    for(int i=0;i<P;i++){if(num[i]>width)width=num[i];tot+=num[i];}
    assert(width>0&&width<2000&&tot<=nr&&off[0]==0);
    ALLOC(pre,P+1,int);ALLOC(mul,nr,uint8_t);
    for(int i=0;i<P;i++)pre[i+1]=pre[i]+num[i];
    for(int a=0;a<nr;a++)if(row[a])mul[pre[ap[a]]+row[a]-1]=am[a];
    u64 diag=0;
    for(int p=0;p<P;p++)if(num[p]){
        int w=num[p];
        ALLOC(g,w*w,u64);
        for(int i=head[p];i;i=next[i-1]){
            int v=i-1;
            int lo=off[v],hi=off[v+1];assert(lo<hi&&lo>=0&&hi<=off[nc]);
            for(int h=lo;h<hi;h++){
                int j=pos[h]; assert(j<w);
                u64 x=val[h]*(u64)mask[v];
                u64 *dest=g+j*w;
                for(int t=lo;t<hi;t++)dest[pos[t]]+=x*val[t];
            }
        }
        u128 sum=0;
        for(int a=0;a<w;a++){
            int x=mul[pre[p]+a];assert(x>=1);
            diag+=g[a*w+a]*x;
            for(int z=0;z<w;z++){
                u64 y=g[a*w+z];
                u128 d0=(u128)y*y*x*mul[pre[p]+z];
                sum+=d0;
            }
        }
        out[2*p]=(u64)sum;out[2*p+1]=(u64)(sum>>64);
        free(g);
    }
    assert(diag==total);
    free(val);free(pos);free(off);free(next);free(head);free(row);free(num);
    free(mask);free(am);free(ap);free(pre);free(mul);
    return 0;
}
