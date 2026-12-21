/* Group two births with either zero or one old-to-new contraction. */
#include "terminal.c"
enum {NPART=64,LIMIT=1048576,BUFF=2048};
typedef struct{U key;double coef[NODES];} Record;
typedef struct{U key;double a[NODES],b[NODES];} Coupled;
static FILE*part[NPART];
static Record block[NPART][BUFF];
static int tail[NPART];static U events[NPART];
static Coupled*set;
static inline U hashkey(U key){return key*11400714819323198485ULL;}
static inline int writeblock(int l){
    events[l]+=tail[l];
    REQUIRE(fwrite(block[l],sizeof(Record),tail[l],part[l])==(size_t)tail[l]);
    tail[l]=0;return 0;
}
static inline Record*post(const byte*h,int m,int t){
    int st;
    U key=minimum(h,m,&st)|((U)m<<56);
    int l=hashkey(key)>>58;
    if(tail[l]==BUFF && writeblock(l))return NULL;
    Record*r=block[l]+tail[l]++;
    r->key=(key<<1)|t;
    return r;
}
static int collect(const Cell**u,int n){
    int m,K,nz;byte h[7];double v;
    REQUIRE(!prep(u,n,h,&m,&v,&K,&nz));
    if(m<3)return 0;
    double c[7][NODES];
    for(int j=0;j<m;j++){
        int x=h[j];
        byte a[7];
        memcpy(a,h,j);memcpy(a+j,h+j+1,m-j-1);
        for(int r=0;r<NODES;r++)c[j][r]=u[r][n].all-u[r][n].early[j];
        if(m<=6){
            Record*p=post(a,m-1,0);REQUIRE(p);
            memcpy(p->coef,c[j],sizeof(c[j]));
        }
        if(m<4)continue;
        for(int k=0;k<j;k++){
            byte b[6];
            memcpy(b,a,k);memcpy(b+k,a+k+1,m-k-2);
            Record*p=post(b,m-2,1);REQUIRE(p);
            for(int r=0;r<NODES;r++)p->coef[r]=-.5*(c[j][r]*vv[h[k]]+c[k][r]*vv[x]);
        }
    }
    return 0;
}
static int reduce(int l,double*out,U*counts){
    REQUIRE(!writeblock(l) && !fseek(part[l],0,SEEK_SET));
    memset(set,0,LIMIT*sizeof(Coupled));
    U incoming=0;int count=0;
    for(;;){
        int m=fread(block[l],sizeof(Record),BUFF,part[l]);
        if(!m)break;
        incoming+=m;
        for(int j=0;j<m;j++){
            Record*r=block[l]+j;
            U key=r->key>>1;
            int i=(hashkey(key)>>34)&(LIMIT-1);
            while(set[i].key && set[i].key!=key)i=(i+1)&(LIMIT-1);
            if(!set[i].key){
                set[i].key=key;
                REQUIRE(++count<LIMIT*8/10);
            }
            double*a=r->key&1?set[i].b:set[i].a;
            for(int j0=0;j0<NODES;j0++)a[j0]+=r->coef[j0];
        }
    }
    REQUIRE(feof(part[l]) && incoming==events[l] && !fclose(part[l]));
    for(int i=0;i<LIMIT;i++)if(set[i].key){
        U tag=set[i].key;
        int m=tag>>56;
        byte h[6];REQUIRE(m>=2&&m<=5);
        for(int j=m-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
        int st;
        REQUIRE(minimum(h,m,&st)==(set[i].key&0xffffffffffffffULL));
        int p=OFFSET-w[root],K=0,nz=1;
        double v=st/48.*(m+1)*(m+2);
        for(int j=0,k=0;j<m;j++){
            int x=h[j];
            k=j&&x==h[j-1]?k+1:1;
            p-=w[x];K+=energy[x];nz+=x!=61;
            v*=k*vv[x];
        }
        REQUIRE(np[p]>0);
        int x=look[p];
        if(x<0)for(int r=0;r<NODES;r++)REQUIRE(!set[i].a[r]);
        counts[m]++;
        for(int j=0;j<np[p];j++){
            int a=pa[p][j],b=pb[p][j];
            int fresh=energy[a]+energy[b],e=K+fresh;
            int nonzero=nz+(a!=61)+(b!=61);
            double y=v*vv[a]*vv[b]*(2-(a==b));
            double aa=x<0?0:(.09*(fresh-energy[x])-.412)*eval_at(set[i].a,m+2,e);
            double bb=eval_at(set[i].b,m+2,e);
            double*row=out+(((m+2)*11+nonzero)*91+e+energy[root])*3;
            row[0]+=aa*aa*y;row[1]+=bb*bb*y;row[2]+=(aa+bb)*(aa+bb)*y;
        }
    }
    return 0;
}
API int coupled(const char*const*paths,const double*weights,double*out,U*counts,const char*const*files){
    REQUIRE(!preprocess(weights));
    memset(tail,0,sizeof(tail));memset(events,0,sizeof(events));
    for(int i=0;i<NPART;i++){part[i]=fopen(files[i],"w+bx");REQUIRE(part[i]);}
    Stream b;
    REQUIRE(!openstream(&b,paths));
    int n,total=0;
    while((n=readstream(&b))>0){
        for(int j=0;j<n;j++)REQUIRE(!collect((const Cell**)b.row,j));
        total+=n;
    }
    REQUIRE(n==0);
    set=calloc(LIMIT,sizeof(Coupled));REQUIRE(set);
    for(int j=0;j<NPART;j++){
        int e=reduce(j,out,counts);if(e)return e;
        counts[6]+=events[j];
    }
    free(set);
    return total;
}
