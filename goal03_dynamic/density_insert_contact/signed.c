/* Signed contact corrections up to degree 4 on all 123 Fourier modes. */
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define REQUIRE(z) do{if(!(z))return -__LINE__;}while(0)
enum{O=27,P=85000,L=170001,SIZE=1<<19};
typedef unsigned char B;
typedef uint64_t U;
typedef struct{B n,h[7];double unused;} Input;
typedef struct{U tag; double first,second;} Entry;
static Entry all[SIZE];
static int p[123],shell[123],lookup[L],root,ng;
static B action[48][123];
static double iv[123],T[5][37][O],b1;
static int used;
static inline U canonical(const B*h,int n){
    U best=UINT64_MAX;
    for(int j=0;j<ng;j++){
        B a[4];
        for(int k=0;k<n;k++){
            int x=action[j][h[k]],t=k;
            while(t && x<a[t-1]){a[t]=a[t-1];t--;}
            a[t]=x;
        }
        U w=0;
        for(int k=0;k<n;k++)w=128*w+a[k];
        if(w<best)best=w;
    }
    return ((U)n<<56)|best;
}
static inline void put(const B*h,int n,const double*cf,double val){
    if(!n||n>4)return;
    int K=0;
    for(int j=0;j<n;j++)K+=shell[h[j]];
    const double*t=T[n][K];
    double m=0,m2=0;
    for(int j=0;j<18;j++)m+=t[j]*cf[j];
    for(int j=18;j<O;j++)m2+=t[j]*cf[j];
    U key=canonical(h,n);
    int i=(key*11400714819323198485ULL)>>(64-19);
    while(all[i].tag&&all[i].tag!=key)i=(i+1)&(SIZE-1);
    if(!all[i].tag){all[i].tag=key;used++;}
    all[i].first+=m*val;all[i].second+=m2*val;
}
API int init(const int*momentum,const int*K,const B*perm,int n,int label){
    REQUIRE(sizeof(Input)==16 && sizeof(Entry)==24);
    root=label;ng=n;
    REQUIRE(n>0 && n<=48);
    memcpy(action,perm,n*123);
    memset(lookup,-1,sizeof(lookup));
    used=0;memset(all,0,sizeof(all));
    b1=1.974-.824*.824/2;
    for(int j=0;j<123;j++){
        p[j]=momentum[j];shell[j]=K[j];
        iv[j]=1/(2.974+9*K[j]);b1-=iv[j]/2;
        lookup[P+p[j]]=j;
    }
    for(int d=1;d<=4;d++)for(int k=0;k<37;k++){
        double x=(2.974*d+9*k)/294.-1;
        double*a=T[d][k];a[0]=1;a[1]=x;
        for(int j=2;j<18;j++)a[j]=2*x*a[j-1]-a[j-2];
        x=(2.974*d+9*k)/378.-1;
        a[18]=1;a[19]=x;
        for(int j=20;j<O;j++)a[j]=2*x*a[j-1]-a[j-2];
    }
    return 0;
}
API int emit(const Input*words,int size,const double*coeff,int b,int c,int other,int create){
    int sum=p[b]+(c<0?0:p[c]),charge=shell[b]+(c<0?0:shell[c]);
    double norm=iv[b]*(c<0?1:iv[c]);
    for(int nr=0;nr<size;nr++){
        const B*h=words[nr].h;
        const double*cf=coeff+nr*O;
        int n=words[nr].n;
        int e=sum+p[root]+(other>=0?p[other]:0);
        for(int j=0;j<n;j++)e+=p[h[j]];
        REQUIRE(!e && n<=6 && used<SIZE*3/4);
        for(int d=0;d<n;d++){
            int x=h[d],z=sum+p[x];
            double scale=norm;
            B r[8];int m=0;
            for(int j=0;j<n;j++)if(j!=d)r[m++]=h[j];
            if(other>=0){
                if(create)r[m++]=other;
                else{
                    int found=-1,mult=0;
                    for(int j=0;j<m;j++)if(r[j]+other==122){found=j;mult++;}
                    if(!mult)continue;
                    r[found]=r[--m];
                    scale*=mult*iv[other];
                }
            }
            if(!z)put(r,m,cf,scale*(c<0?b1:2*(.09*(charge-shell[x])-.412)));
            if(m+1<=4){
                int t=lookup[P+z];
                if(t>=0){
                    r[m]=t;
                    double coef=c<0?2*(.09*(charge+shell[t]-shell[x])-.412):-1;
                    put(r,m+1,cf,scale*coef);
                }
            }
            if(c<0&&m+2<=4){
                for(int k=0;k<123;k++){
                    int t=lookup[P+z-p[k]];
                    if(t<k)continue;
                    r[m]=k;r[m+1]=t;
                    put(r,m+2,cf,-scale/(1+(k==t)));
                }
            }
            for(int j=0;j<m;j++){
                B a[8];int l=0;
                for(int k=0;k<m;k++)if(k!=j)a[l++]=r[k];
                int v=r[j],w=z+p[v];
                if(!w){
                    double coef=c<0?2*(.09*(charge+shell[v]-shell[x])-.412):-1;
                    put(a,l,cf,scale*iv[v]*coef);
                }
                if(c>=0)continue;
                int t=lookup[P+w];
                if(t>=0&&m<=4){a[l]=t;put(a,m,cf,-scale*iv[v]);}
                for(int k=0;k<j;k++)if(w+p[r[k]]==0){
                    /* k<j, hence its position in a is still k. */
                    B left[8];int nt=0;
                    for(int t0=0;t0<l;t0++)if(t0!=k)left[nt++]=a[t0];
                    put(left,nt,cf,-scale*iv[v]*iv[r[k]]);
                }
            }
        }
    }
    return 0;
}
API int readback(Entry*data){
    int k=0;
    for(int i=0;i<SIZE;i++)if(all[i].tag)data[k++]=all[i];
    REQUIRE(k==used);
    return k;
}
