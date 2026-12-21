/* Squared norm before symmetrization. Pairing support is tested per labelled slot. */
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define REQUIRE(z) do{if(!(z))return -__LINE__;}while(0)
enum{O=18,P=85000,L=170001};
typedef unsigned char B;
typedef struct{B n,h[7];double unused;} Input;
static int p[123],shell[123],lookup[L];
static double q[123],T[8][64][O],lam[8][64];
API int init(const int*momentum,const int*K){
    REQUIRE(sizeof(Input)==16);
    memset(lookup,-1,sizeof(lookup));
    for(int j=0;j<123;j++){
        p[j]=momentum[j];shell[j]=K[j];
        q[j]=2.974+9*K[j];
        REQUIRE(p[j]>=-13000 && p[j]<=13000);
        lookup[P+p[j]]=j;
    }
    for(int d=0;d<=7;d++)for(int k=0;k<64;k++){
        double v=2.974*d+9*k;
        double x=2*v/588-1;
        lam[d][k]=v;
        double*a=T[d][k];a[0]=1;a[1]=x;
        for(int j=2;j<O;j++)a[j]=2*x*a[j-1]-a[j-2];
    }
    return 0;
}
static const int shift[6]={0,1,-1,2,0,-2};
static inline void accumulate(double*result,const double*h,const double*A,int n,int c){
    if(n<=0||n>7)return;
    double*x=result+(c*8+n)*9;
    double total=0,inv=0,pos=0;
    for(int j=0;j<=9*n;j++){
        double value=A[j];
        if(!value)continue;
        const double*b=T[n][j];
        double f=0;
        for(int i=0;i<O;i++)f+=b[i]*h[3+i];
        total+=value;
        double v=lam[n][j];
        x[3]+=f*f*value;
        x[4]+=f*f*value/v;
        x[5]+=f*f*value*v;
        inv+=value/v;pos+=value*v;
    }
    for(int i=0;i<3;i++)x[i]+=h[i]*h[i]*total;
    double end=h[3+O]*h[3+O];
    x[6]+=end*total;x[7]+=end*inv;x[8]+=end*pos;
}
API int batch(const Input*words,int size,const double*coeff,int root,int sum,int other,
              int create,int maxr,const double*cost,double*result){
    for(int nrow=0;nrow<size;nrow++){
        const B*h=words[nrow].h;
        int n=words[nrow].n;
        int m=n-1+(other<0?0:(create?1:-1));
        int e=sum+p[root]+(other>=0?p[other]:0);
        for(int j=0;j<n;j++)e+=p[h[j]];
        REQUIRE(!e && m+maxr<=7);
        if(m<0)continue;
        double pay[6][64]={{0}};
        for(int d=0;d<n;d++){
            int x=h[d],z=sum+p[x];
            double weight=q[x];
            B r[7];int len=0,k=0;
            for(int j=0;j<n;j++)if(j!=d){r[len++]=h[j];k+=shell[h[j]];}
            if(other>=0){
                int y=create?other:122-other,j0=-1,mult=0;
                for(int j=0;j<len;j++)if(r[j]==y){mult++;j0=j;}
                if(create){k+=shell[y];r[len++]=y;mult++;}
                else{
                    if(!mult)continue;
                    r[j0]=r[--len];k-=shell[y];
                }
                weight*=mult/q[other];
            }
            REQUIRE(len==m);
            if(!z)pay[0][k]+=weight*cost[0];
            int t=lookup[P+z];
            if(t>=0)pay[1][k+shell[t]]+=weight*cost[1+t];
            if(maxr==2){
                const double*B=cost+125+19*x;
                for(int i=0;i<=18;i++)if(B[i])pay[3][k+i]+=weight*B[i];
            }
            for(int j=0;j<m;j++){
                int v=r[j],w=z+p[v],kk=k-shell[v];
                if(!w)pay[2][kk]+=weight*cost[124]/m;
                if(maxr<2)continue;
                int t=lookup[P+w];
                if(t>=0)pay[4][kk+shell[t]]+=weight*cost[2462+t]/m;
                for(int i=0;i<j;i++)if(w+p[r[i]]==0)
                    pay[5][kk-shell[r[i]]]+=2*weight*cost[2585]/(m*(m-1));
            }
        }
        for(int c=0;c<(maxr==2?6:3);c++){
            int nout=m+shift[c];
            int last=nout>0?9*nout:-1;
            for(int j=last+1;j<64;j++)REQUIRE(!pay[c][j]);
            accumulate(result,coeff+nrow*(4+O),pay[c],nout,c);
        }
    }
    return 0;
}
