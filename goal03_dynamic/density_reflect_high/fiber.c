/* Four/five oriented survivors, or closed m6 output. Seven old legs maximum.
   Compact temporary records contain only survivor id, source id and labelled position. */
#include "../density_oct/basis.c"
#include <math.h>
enum{PARTS=64,BATCH=1024,SLAB=1<<21};
typedef struct{byte n,h[7];double ignore;} Word;
static FILE*part[PARTS];
static U posts[PARTS][BATCH];
static int used[PARTS],kin[123];
static double cov[123];
static inline int flush(int i){
    REQUIRE(fwrite(posts[i],8,used[i],part[i])==(size_t)used[i]);used[i]=0;return 0;
}
static inline int post(const byte*h,int n,unsigned index,unsigned slot){
    int st;U key=minimum(h,n,&st);
    if(n==6)key>>=7;
    key|=(U)(n-4)<<35;
    int p=(key*11400714819323198485ULL)>>58;
    posts[p][used[p]++]=(key<<27)|((U)slot<<21)|index;
    if(used[p]==BATCH)REQUIRE(!flush(p));
    return 0;
}
static double orbit(const byte*h,int n,int *st,int*k,int*p){
    U key=minimum(h,n,st);
    if(key!=pack(h,n))return -1;
    double result=*st/48.;
    int r=0;
    for(int j=0;j<n;j++){
        int i=h[j];
        r=j&&i==h[j-1]?r+1:1;
        result*=r*cov[i];*k+=kin[i];*p+=w[i];
    }
    return result;
}
static void radix(U*x,U*y,int n){
    int c[2048];
    for(int b=27;b<64;b+=10){
        memset(c,0,sizeof(c));
        for(int j=0;j<n;j++)c[(x[j]>>b)&1023]++;
        for(int j=0,a=0;j<1024;j++){int k=c[j];c[j]=a;a+=k;}
        for(int j=0;j<n;j++)y[c[(x[j]>>b)&1023]++]=x[j];
        U*z=x;x=y;y=z;
    }
}
API int evaluate(const Word*src,int n,double*coef,int r,int mark,const char*const*files,
                  const int*shell,int buckets,double*out,U*stats){
    REQUIRE(n<SLAB && r>0 && r<=32);
    for(int i=0;i<123;i++){cov[i]=500./s[i];kin[i]=(s[i]-1487)/4500;}
    for(int i=0;i<PARTS;i++){part[i]=fopen(files[i],"w+bx");REQUIRE(part[i]);used[i]=0;}
    int a0[32],b0[32],t=0;
    for(int i=0;i<7;i++)for(int j=0;j<i;j++){a0[t]=i;b0[t]=j;t++;}
    for(int u=0;u<n;u++){
        const byte*h=src[u].h;
        int m=src[u].n;
        if(m<5)continue;
        REQUIRE(m<=7);
        int st,k=0,p=w[mark];double wt=orbit(h,m,&st,&k,&p);
        REQUIRE(!p && wt>0);
        double*a=coef+u*r;double y=1/sqrt(wt);
        for(int j=0;j<r;j++)a[j]*=y;
        if(m<=6)for(int i=0;i<m;i++){
            byte g[6];memcpy(g,h,i);memcpy(g+i,h+i+1,m-i-1);
            REQUIRE(!post(g,m-1,u,i));
        }
        if(m>=6)for(int i=0;i<m*(m-1)/2;i++){
            int x=a0[i],y=b0[i];
            byte g[6];
            for(int j=0,e=0;j<m;j++)if(j!=x && j!=y)g[e++]=h[j];
            REQUIRE(!post(g,m-2,u,7+i));
            if(m==7){
                int l=look[OFFSET+w[h[x]]+w[h[y]]];
                if(l>=0){g[5]=l;REQUIRE(!post(g,6,u,28+i));}
            }
        }
    }
    U*X=malloc(SLAB*8);U*Y=malloc(SLAB*8);REQUIRE(X && Y);
    for(int b=0;b<PARTS;b++){
        REQUIRE(!flush(b) && !fseek(part[b],0,SEEK_SET));
        int count=fread(X,8,SLAB,part[b]);
        REQUIRE(count<SLAB && feof(part[b]) && !fclose(part[b]));
        radix(X,Y,count);
        for(int j=0;j<count;){
            U key=X[j]>>27;
            byte g[6];
            int m=4+(key>>35);
            REQUIRE(m>=4&&m<=6);
            double val[64]={0};
            U tag=key;
            int p=w[mark];
            for(int d=(m==6?4:m-1);d>=0;d--){g[d]=tag&127;tag>>=7;p+=w[g[d]];}
            if(m==6){int x=look[OFFSET-p];REQUIRE(x>=0);g[5]=x;}
            int st,k=0;p=w[mark];
            double wt=orbit(g,m,&st,&k,&p);
            REQUIRE(wt>0 && k<64 && (m<6||!p));
            int loc=m==6?0:shell[OFFSET-p];
            REQUIRE(loc>=0&&loc<buckets);
            if(m<6)wt*=(m+1)*(m+2);
            int from=j;
            for(;j<count&&X[j]>>27==key;j++){
                int slot=(X[j]>>21)&63,ix=X[j]&(SLAB-1);
                int off=0;double fac=1;
                if(slot>=7){
                    int s1=slot-(slot>=28?28:7);
                    int x=src[ix].h[a0[s1]],y=src[ix].h[b0[s1]];
                    if(slot>=28){
                        int z=look[OFFSET+w[x]+w[y]];
                        REQUIRE(z>=0 && m==6);
                        fac=2*(cov[y]*(.09*(kin[y]+kin[z]-kin[x])-.412)+cov[x]*(.09*(kin[x]+kin[z]-kin[y])-.412));
                    }else{fac=-.5*(cov[y]+cov[x]);off=r;}
                }
                for(int k0=0;k0<r;k0++)val[k0+off]+=coef[ix*r+k0]*fac;
            }
            stats[(m-4)*2]++;stats[(m-4)*2+1]+=j-from;
            int t=(m-4)*buckets*64+64*loc+k;
            double *z=out+((size_t)t)*4*r*r;
            for(int l=0;l<2*r;l++)for(int u=0;u<2*r;u++)z[l*2*r+u]+=wt*val[l]*val[u];
        }
    }
    free(X);free(Y);return 0;
}
