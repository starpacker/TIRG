#define ADD_SOURCE 1
static int add_source(unsigned char*,int,int,double*);
#define EXTRA 1
/* Omitted-rank diagnostics on degree-six Galerkin solutions.
   Keep off-diagonal terms across the current components. */
#include "graph.c"
enum{DIMS=1};
static double *rhs,*cov;
static int rankO;
static long long int nseen,nimg;
#ifdef EXTRA
#include "compact_joined.h"
#endif
static int term7(byte*h){
    int st,n=rankO;
    if(minimum(h,n,&st)!=pack(h,n))return 0;
    int orbit=48/st;
    double rate=0,q=orbit;
    double z[DIMS]={0};
    for(int i=0,b=1;i<n;i++){
        b=(i&&h[i-1]==h[i])?b+1:1;
        rate+=en[h[i]];q*=b*w0[h[i]];
        if(i&&h[i]==h[i-1])continue;
        int x=h[i];
        for(int j=i+1;j<n;j++){
            if(j>i+1&&h[j]==h[j-1])continue;
            int y=h[j];
            for(int k=n==7?-1:j+1;k<n;k=k<0?j+1:k+1){
                if(k>j+1&&h[k]==h[k-1])continue;
                int a=look[OFFSET+w[x]+w[y]+(k<0?0:w[h[k]])];
                if(a<0)continue;
                byte out[6];int r=0,m=1;
                for(int t=0;t<n;t++)if(t!=i&&t!=j&&t!=k){
                    out[r++]=h[t];m+=h[t]==a;
                }
                out[r++]=a;
                int t=slot(words,minimum(out,r,&st)|((U)r<<56))->pos-1;
                REQUIRE(t>=0 && t<count);
                double v=k<0?(x==y?1:2)*(.01*(en[x]+en[y]-en[a]-2.974)-.412):
                              (x==h[k]?-1./6:(x==y||y==h[k]?-.5:-1.));
                v*=m/orp[t];
                for(int l=0;l<DIMS;l++)z[l]+=rhs[DIMS*t+l]*v;
            }
        }
    }
    int bin=(int)round((rate-n*2.974)/9);
    REQUIRE(bin>=0&&bin<=9*n);
    double*P=cov+bin*DIMS*DIMS;
    for(int l=0;l<DIMS;l++)for(int t=0;t<=l;t++)P[l*DIMS+t]+=q*z[l]*z[t]/rate;
#ifdef EXTRA
    int u=spool(h,n,orbit,q,rate,z);if(u)return u;
#endif
    nseen++;nimg+=orbit;
    return 0;
}
static int descend7(byte*h,int k,int sum){
    if(k==rankO-2){
        int p=OFFSET-sum;
        for(int j=0;j<np[p];j++){
            if(pa[p][j]<h[k-1])continue;
            h[k]=pa[p][j];h[k+1]=pb[p][j];
            int t=term7(h);if(t)return t;
        }
        return 0;
    }
    for(int i=k?h[k-1]:0;i<123;i++){
        if(k?first[i]<h[0]:first[i]!=i)continue;
        h[k]=i;int st;
        if(pack(h,k+1)==minimum(h,k+1,&st)){int t=descend7(h,k+1,sum+w[i]);if(t)return t;}
    }
    return 0;
}
API int inspectrows(int m,double*sol,double*gram,long long int*stats){
    REQUIRE(m==7||m==8);
    rankO=m;cov=gram;rhs=sol;nseen=nimg=0;
    byte H[8];int rc=descend7(H,0,0);stats[0]=nseen;stats[1]=nimg;return rc;
}
static U *newkeys;
static I *newterms;
static int length,pos1;
API void addinit(int n,U*keys,I*values){
    newkeys=keys;newterms=values;length=n;pos1=0;
}
static int add_source(byte*h,int n,int orbit,double*z){
    U key=((U)n<<56)+pack(h,n);
    if(pos1==length)return 0;
    REQUIRE(key<=newkeys[pos1]);
    if(key==newkeys[pos1]){
        double v=(double)newterms[pos1]/((U)1<<58);
        REQUIRE(fabs(v)<3200);
        z[0]+=v/orbit;
        pos1++;
    }
    return 0;
}
API int left(void){return length-pos1;}
