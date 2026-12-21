/* Unprojected pure creations from the common field, resolved by output frequency. */
#include "insert.c"
enum {NODES=9};
static double qv[123],vv[123];
static int energy[123];
typedef struct {int add,fresh;double w;} Lot;
static Lot kernels[4][123][100];
static int size[4][123];
static double lag[10][82][NODES];
static int preprocess(const double*weights){
    memcpy(lag,weights,sizeof(lag));
    for(int i=0;i<123;i++){
        qv[i]=s[i]/500.;vv[i]=1/qv[i];energy[i]=(s[i]-1487)/4500;
    }
    memset(size,0,sizeof(size));
    for(int x=0;x<123;x++){
        double powr[4][4][28]={0};
        for(int i=0;i<123;i++){
            int p=OFFSET+w[x]-w[i];
            int j=look[p];
            if(j>=0){
                int e=energy[i]+energy[j];
                double val=.09*(e-energy[x])-.412;
                powr[2][(i!=61)+(j!=61)][e]+=vv[i]*vv[j]*val*val;
            }
            for(int k=0;k<np[p];k++){
                int u=pa[p][k],v=pb[p][k];
                int e=energy[i]+energy[u]+energy[v];
                powr[3][(i!=61)+(u!=61)+(v!=61)][e]+=vv[i]*vv[u]*vv[v]*(2-(u==v))/36;
            }
        }
        for(int b=2;b<=3;b++)for(int t=0;t<=b;t++)for(int e=0;e<=9*b;e++)
            if(powr[b][t][e]){
                int j=size[b][x]++;
                REQUIRE(j<100);
                kernels[b][x][j]=(Lot){e,t,powr[b][t][e]};
            }
    }
    return 0;
}
static inline double eval_at(const double*a,int n,int k){
    double sum=0;
    for(int j=0;j<NODES;j++)sum+=a[j]*lag[n][k][j];
    return sum;
}
static int prep(const Cell**u,int n,byte*h,int*degree,double*norm,int*K,int*live){
    U key=u[0][n].tag;
    for(int j=1;j<NODES;j++)REQUIRE(u[j][n].tag==key);
    int k=key>>56;
    REQUIRE(k>0&&k<8);
    *degree=k;
    for(int j=k-1;j>=0;j--){h[j]=key&127;key>>=7;}
    int st;REQUIRE(minimum(h,k,&st)==pack(h,k));
    double v=st/48.;
    int mass=0,nz=0,wave=w[root];
    for(int j=0,r=0;j<k;j++){
        int x=h[j];r=j&&x==h[j-1]?r+1:1;
        v*=r*vv[x];mass+=energy[x];nz+=x!=61;wave+=w[x];
    }
    REQUIRE(!wave);
    *norm=v;*K=mass;*live=nz;return 0;
}
static int pure(const Cell**u,int n,double*out){
    int m,K,nz;double weight;byte h[7];
    REQUIRE(!prep(u,n,h,&m,&weight,&K,&nz));
    if(m<3)return 0;
    for(int j=0;j<m;j++){
        int x=h[j],t=K-energy[x],w0=nz-(x!=61)+1;
        double coeff[NODES];
        for(int z=0;z<NODES;z++)coeff[z]=u[z][n].all-u[z][n].early[j];
        for(int b=2;b<=3;b++){
            int r=m-1+b;
            int idx=(((b-2)*10+r)*11+w0)*91+t+energy[root];
            double fac=weight*qv[x]*m*(m+1)*(b==3?m+2:1);
            for(int k=0;k<size[b][x];k++){
                Lot a=kernels[b][x][k];
                double v=eval_at(coeff,r,t+a.add);
                out[idx+91*a.fresh+a.add]+=v*v*fac*a.w;
            }
        }
    }
    return 0;
}
typedef struct{Cell*row[NODES];FILE*f[NODES];} Stream;
static int openstream(Stream*b,const char*const*paths){
    for(int i=0;i<NODES;i++){
        b->row[i]=malloc(sizeof(Cell)*16384);
        b->f[i]=fopen(paths[i],"rb");
        REQUIRE(b->row[i] && b->f[i]);
    }
    return 0;
}
static int readstream(Stream*b){
    size_t n=0;
    for(int i=0;i<NODES;i++){
        size_t k=fread(b->row[i],sizeof(Cell),16384,b->f[i]);
        if(!i)n=k;else REQUIRE(n==k);
        if(!n){REQUIRE(feof(b->f[i])&&!fclose(b->f[i]));free(b->row[i]);}
    }
    return (int)n;
}
API int stream(const char*const*paths,const double*weights,double*out){
    REQUIRE(!preprocess(weights));
    Stream b;
    REQUIRE(!openstream(&b,paths));
    int n,total=0;
    while((n=readstream(&b))>0){
        for(int j=0;j<n;j++)REQUIRE(!pure((const Cell**)b.row,j,out));
        total+=n;
    }
    REQUIRE(n==0);return total;
}
