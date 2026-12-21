/* Canonical fixed terminal momentum. Keep only rate-resolved Gram matrices. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef uint64_t U;
enum{BITS=20,SIZE=1u<<BITS,MASK=SIZE-1,RAD=16384,SPAN=32769,D=18,N=123};
#define KEY ((1ull<<35)-1)
typedef struct{B i[3];} Row;
static U indexer[SIZE];
static int count[SPAN],offset[SPAN+1],grid[SPAN],gnum,L,required;
static Row triple[318000];
static int mom[N],ell[N];
static double qinv[N];
static const double *source,*theta,*pair;
static double *mat;
static U *counter;
static B group[8][N];
static inline int lookup(U z){
    int i=z*11400714819323198485ULL>>(64-BITS);
    while(indexer[i]&&(indexer[i]&KEY)!=z)i=(i+1)&MASK;
    return i;
}
static inline U pack(const B *H,int n){
    U z=0;B a[5];
    for(int i=0;i<n;i++){
        int j=i;
        while(j&&a[j-1]>H[i]){a[j]=a[j-1];j--;}
        a[j]=H[i];
    }
    for(int i=0;i<n;i++)z=(z<<7)|(a[i]+1);
    return z;
}
static int build(int n,const B*names){
    memset(indexer,0,sizeof(indexer));
    int k=0;
    for(int i=0;i<n;i++){
        const B*h=names+6*i;
        if(h[0]<4||h[0]>5)return -1;
        for(int g=0;g<gnum;g++){
            B a[5];
            for(int j=0;j<h[0];j++)a[j]=group[g][h[j+1]];
            U z=pack(a,h[0]);
            int h0=lookup(z);
            U v=z+(((U)i+1)<<35);
            if(indexer[h0]&&indexer[h0]!=v)return -2;
            k+=!indexer[h0];
            indexer[h0]=v;
            if(k>SIZE*8/10)return -3;
        }
    }
    return k;
}
static int suffix(void){
    for(int j=0;j<SPAN;j++){count[j]=0;grid[j]=-1;}
    for(int j=0;j<N;j++)grid[mom[j]+RAD]=j;
    for(int i=0;i<N;i++)for(int j=i;j<N;j++)for(int k=j;k<N;k++)count[RAD+mom[i]+mom[j]+mom[k]]++;
    offset[0]=0;
    for(int i=0;i<SPAN;i++){
        offset[i+1]=offset[i]+count[i];
        count[i]=0;
    }
    if(offset[SPAN]>318000)return -1;
    for(int i=0;i<N;i++)for(int j=i;j<N;j++)for(int k=j;k<N;k++){
        int p=RAD+mom[i]+mom[j]+mom[k];
        Row t={{i,j,k}};
        triple[offset[p]+count[p]++]=t;
    }
    return 0;
}
static inline int representative(B*h){
    int eq=0;
    for(int g=0;g<gnum;g++){
        B a[7];
        for(int j=0;j<L;j++){
            B x=group[g][h[j]];
            if(x<h[0])return 0;
            int i=j;
            while(i&&a[i-1]>x){a[i]=a[i-1];--i;}
            a[i]=x;
        }
        int cmp=memcmp(a,h,L);
        if(cmp<0)return 0;
        eq+=cmp==0;
    }
    if(!eq||gnum%eq)return -1;
    return gnum/eq;
}
static inline int split(const B*h,int a,int b,int c,double*y){
    int t=grid[RAD+mom[h[a]]+mom[h[b]]+(c>=0?mom[h[c]]:0)];
    if(t<0)return 0;
    B r[5];
    int n=0;
    for(int i=0;i<L;i++)if(i!=a&&i!=b&&i!=c)r[n++]=h[i];
    r[n++]=t;
    U val=indexer[lookup(pack(r,n))];
    if(!val)return -1;
    const double *v=source+((val>>35)-1)*D;
    double w=c>=0?-1.:pair[h[a]*N+h[b]];
    for(int j=0;j<D;j++)y[j]+=w*v[j];
    return 1;
}
static inline int accumulate(B*h){
    ++counter[0];
    int o=representative(h);
    if(o<=0)return o;
    ++counter[1];
    counter[2]+=o;
    double w=o;
    int mass=0;
    for(int j=0,n=0;j<L;j++){
        n=(j&&h[j]==h[j-1])?n+1:1;
        w*=qinv[h[j]]/n;
        mass+=ell[h[j]];
    }
    if(mass<0||mass>63)return -2;
    double y[D]={0},a[10]={0};
    int done=0;
    for(int j=0;j<L;j++){
        int p=RAD+mom[h[j]];
        for(int c=0;c<4;c++)a[c]+=theta[c*SPAN+p];
        for(int k=0;k<j;k++){
            int t=p+mom[h[k]];
            for(int c=4;c<7;c++)a[c]+=theta[c*SPAN+t];
            if(L==6){
                int hit=split(h,j,k,-1,y);
                if(hit<0)return -3;
                done+=hit;
            }
            for(int l=0;l<k;l++){
                int r=t+mom[h[l]];
                a[7]+=theta[7*SPAN+r];
                a[8]+=theta[8*SPAN+r];
                int hit=split(h,j,k,l,y);
                if(hit<0)return -4;
                done+=hit;
            }
        }
    }
    if(!done)return 0;
    counter[3]+=done;
    ++counter[4];
    a[9]=1;
    for(int z=0;z<10;z++){
        if(a[z]==0.)continue;
        double weight=w*a[z];
        double *v=mat+(z*64+mass)*D*D;
        for(int i=0;i<D;i++){
            double u=weight*y[i];
            for(int j=0;j<D;j++)v[i*D+j]+=u*y[j];
        }
    }
    return 0;
}
static int visit(B*h,int n,int p,int lo){
    if(n==L-3){
        int addr=RAD+p;
        if(addr<0||addr>=SPAN)return -5;
        for(int a=offset[addr+1]-1;a>=offset[addr];a--){
            if(triple[a].i[0]<lo)break;
            memcpy(h+n,triple[a].i,3);
            int rc=accumulate(h);
            if(rc)return rc;
        }
    }else for(int i=lo;i<N;i++){
        h[n]=i;
        int rc=visit(h,n+1,p-mom[i],i);
        if(rc)return rc;
    }
    return 0;
}
API int sweep(int degree,int k,int n,int reps,const int*c,const int*m,const B*sym,const double*iv,
  const B*names,const double*wave,const double*quad,const double*blocks,U*cnt,double*G){
    if(reps<1||reps>8||degree<6||degree>7)return -1;
    L=degree;required=k;gnum=reps;
    memcpy(mom,c,sizeof(mom));memcpy(ell,m,sizeof(ell));memcpy(qinv,iv,sizeof(qinv));memcpy(group,sym,N*gnum);
    source=wave;theta=blocks;pair=quad;counter=cnt;mat=G;
    int used=build(n,names);
    if(used<0)return used-10;
    if(suffix())return -14;
    B h[7];
    int rc=visit(h,0,required,0);
    if(rc)return rc-20;
    if(counter[0]!=counter[2])return -30;
    return used;
}
