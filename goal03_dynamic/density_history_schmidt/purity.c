#undef NDEBUG
/* Upper bounds on purity of a sorted symmetric kernel, by a row triangle.
   Every integer addition in a data-dependent large sum is checked for carry.
   Define no NDEBUG. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#if defined(NDEBUG)
#error assertions required
#endif
typedef unsigned long long u64;
typedef __uint128_t u128;
static int C[130][7];
static int fact(const unsigned char *h,int d){
    int u=1,w=1;for(int i=1;i<d;i++){u=h[i]==h[i-1]?u+1:1; w*=u;}return w;
}
static int code(const unsigned char *a,int r){
    int z=0; for(int i=0;i<r;i++)z+=C[a[i]+i][i+1]; return z;
}
static u64 up(u64 x){
    u64 y=(u64)sqrt((double)x);
    assert(y<=((u64)1<<32));
    if((u128)y*y<x)y++;
    assert((u128)y*y>=x);
    return y;
}
int purity(int n,int d,int r,const unsigned char*H,const u64 *V,const int *mom,u64 *out) {
    assert(d>=4 && d<=6 && r>=2 && r<=d/2);
    int b=d-r;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];
    }
    int nr=C[122+r][r],nc=C[122+b][b];
    int s=0; unsigned char A[20][6],B[20][6];
    for(int c=0;c<(1<<d);c++)if(__builtin_popcount(c)==r){
        int u=0,v=0;
        for(int i=0;i<d;i++){if(c&(1<<i))A[s][u++]=i;else B[s][v++]=i;}
        s++;
    }
    assert(s==C[d][r]);
    u64 *mass=calloc(nr,sizeof(u64)),*temp=calloc(nc,sizeof(u64));
    int *idx=calloc(nc,sizeof(int));assert(mass&&temp&&idx);
    for(int k=0;k<n;k++) {
        const unsigned char *h=H+(size_t)d*k;
        for(int i=0;i<d;i++){assert(h[i]<123);if(i)assert(h[i-1]<=h[i]);}
        int m=fact(h,d);assert(V[k]<(1ULL<<26));
        u64 z=V[k]*V[k]*m;
        for(int j=0;j<s;j++){
            int a=0;
            for(int i=0;i<r;i++)a+=C[h[A[j][i]]+i][i+1];
            assert(a<nr && mass[a]<=UINT64_MAX-z);mass[a]+=z;
        }
    }
    for(int k=0;k<n;k++){
        const unsigned char *h=H+(size_t)d*k;
        for(int j=0;j<s;j++) {
            unsigned char ar[4],br[4];
            int p=0;
            for(int i=0;i<r;i++){ar[i]=h[A[j][i]];p+=mom[ar[i]];}
            for(int i=0;i<b;i++)br[i]=h[B[j][i]];
            int a=code(ar,r),v=code(br,b);
            assert(a<nr && v<nc && p>=-11000 && p<=11000);
            int z=fact(ar,r)*fact(br,b);
            assert(mass[a]<=UINT64_MAX/z);
            u64 y=up(mass[a]*z)*V[k];
            assert(temp[v]<=UINT64_MAX-y && (!temp[v]||idx[v]==p));
            temp[v]+=y;idx[v]=p;
        }
    }
    u128 *terms=calloc(22001,sizeof(u128));assert(terms);
    for(int v=0;v<nc;v++)if(temp[v]){
        u128 y=(u128)temp[v]*temp[v];
        int a=idx[v]+11000;
        terms[a]+=y;assert(terms[a]>=y);
    }
    for(int i=0;i<22001;i++){out[2*i]=(u64)terms[i];out[2*i+1]=(u64)(terms[i]>>64);}
    free(terms);free(mass);free(temp);free(idx);
    return 0;
}
