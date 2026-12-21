/* Signed zero- and one-birth outputs with full contraction across the marker. */
#include "terminal.c"
typedef struct{U tag;double val;} Slot;
static Slot*dict;
static U entries,visits;
static double k0,k1;
#define TICK 16777216
static inline void put(const byte*h,int m,double v){
    int st;
    U tag=minimum(h,m,&st)|((U)m<<56);
    U i=(tag*11400714819323198485ULL)>>40;
    while(dict[i].tag && dict[i].tag!=tag)i=(i+1)&(TICK-1);
    if(!dict[i].tag){dict[i].tag=tag;entries++;}
    dict[i].val+=v;visits++;
}
static inline double quad(int x,int y,int z){
    return .09*(energy[y]+energy[z]-energy[x])-.412;
}
static inline void contract(const byte*h,int m,int K,int mask,int a,int p,double coef[7][NODES]){
    int out=look[p+OFFSET];
    if(out<0 || (a==4&&p))return;
    byte r[7],A[4],pos[4];
    int l=0,e=0;
    for(int j=0;j<m;j++){
        if((mask>>j)&1){
            int x=h[j];A[l]=x;pos[l++]=j;K-=energy[x];
        }else r[e++]=h[j];
    }
    if(!p){
        double val=0;
        for(int j=0;j<a;j++){
            double v=a==1?k0:a==2?k1:a==3?2*quad(A[j],A[(j+1)%3],A[(j+2)%3]):-1;
            for(int k=0;k<a;k++)if(k!=j)v*=vv[A[k]];
            val+=v*eval_at(coef[pos[j]],e,K);
        }
        put(r,e,val);
    }
    if(a!=4){
        double val=0;
        for(int j=0;j<a;j++){
            double v=a==1?k1:a==2?2*quad(A[j],A[1-j],out):-1;
            for(int k=0;k<a;k++)if(k!=j)v*=vv[A[k]];
            val+=v*eval_at(coef[pos[j]],e+1,K+energy[out]);
        }
        r[e]=out;put(r,e+1,val);
    }
}
static int pass(const Cell**u,int n){
    int m,K,nz;double weight;byte h[7];
    REQUIRE(!prep(u,n,h,&m,&weight,&K,&nz));
    if(!n)REQUIRE(entries<TICK*8/10);
    double coef[7][NODES];
    for(int i=0;i<m;i++){
        for(int j=0;j<NODES;j++)coef[i][j]=u[j][n].all-u[j][n].early[i];
        int I=1<<i,p=w[h[i]];
        contract(h,m,K,I,1,p,coef);
        for(int j=0;j<i;j++){
            int J=I|(1<<j),q=p+w[h[j]];
            contract(h,m,K,J,2,q,coef);
            for(int k=0;k<j;k++){
                int M=J|(1<<k),s=q+w[h[k]];
                contract(h,m,K,M,3,s,coef);
                for(int l=0;l<k;l++)if(s==-w[h[l]])contract(h,m,K,M|(1<<l),4,0,coef);
            }
        }
    }
    return 0;
}
API int low(const char*const*paths,const double*weights,double*out,U*stats,const char*dst){
    REQUIRE(!preprocess(weights));
    entries=visits=0;
    dict=calloc(TICK,sizeof(Slot));REQUIRE(dict);
    k0=-.824-.824*.824*.824/6;k1=1.974-.824*.824/2;
    for(int i=0;i<123;i++){
        k0+=(.18*energy[i]-.412)*vv[i];
        k1-=.5*vv[i];
    }
    Stream b;
    REQUIRE(!openstream(&b,paths));
    int n,total=0;
    while((n=readstream(&b))>0){
        for(int j=0;j<n;j++)REQUIRE(!pass((const Cell**)b.row,j));
        total+=n;
    }
    REQUIRE(n==0);
    FILE*f=dst?fopen(dst,"wbx"):NULL;REQUIRE(!dst||f);
    for(int i=0;i<TICK;i++){
        if(!dict[i].tag)continue;
        U tag=dict[i].tag;int n=tag>>56;
        byte h[7];
        REQUIRE(n>=1 && n<=7);
        for(int j=n-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
        int st;
        REQUIRE(minimum(h,n,&st)==pack(h,n));
        int K=energy[root],nz=1,mom=w[root];
        double y=st/48.;
        for(int j=0,l=0;j<n;j++){
            int x=h[j];l=j&&x==h[j-1]?l+1:1;
            K+=energy[x];nz+=x!=61;mom+=w[x];y*=l*vv[x];
        }
        REQUIRE(!mom && K<=90 && !(K&1));
        out[(n*11+nz)*91+K]+=y*dict[i].val*dict[i].val;
        stats[n]++;
        if(f)REQUIRE(fwrite(dict+i,sizeof(Slot),1,f)==1);
    }
    if(f)REQUIRE(!fclose(f));
    free(dict);
    stats[8]=entries;stats[9]=visits;
    return total;
}
