/* Aggregate all balanced endpoint words J= X_E U_E, including the contractions. */
#include "../density_oct/basis.c"
typedef struct{byte n,h[7];double c;} Term;
typedef struct{U tag;double amp;} Cell;
static int bits,len;
static Cell *items;
static inline int keep(const byte*h,int n,double amp){
    int st=48;
    U key=((U)(n+1)<<56);
    if(n)key|=minimum(h,n,&st);
    U i=(key*11400714819323198485ULL)>>(64-bits);
    while(items[i].tag && items[i].tag!=key)i=(i+1)&(((U)1<<bits)-1);
    Cell*t=&items[i];
    if(!t->tag){
        t->tag=key;len++;REQUIRE(5*len<4*(1<<bits));
    }
    t->amp+=amp;
    return 0;
}
static int product_end(byte*h,int n,const byte*E,int m,double amp){
    if(!m)return keep(h,n,amp);
    REQUIRE(n<8);
    int x=E[0];
    h[n]=x;
    REQUIRE(!product_end(h,n+1,E+1,m-1,amp));
    int cnt=0,first=-1;
    for(int i=0;i<n;i++)if(h[i]+x==122){cnt++;first=i;}
    if(cnt){
        byte z[8];
        memcpy(z,h,n);z[first]=z[n-1];
        REQUIRE(!product_end(z,n-1,E+1,m-1,amp*cnt*500./s[x]));
    }
    return 0;
}
API int begin(int size){
    REQUIRE(size>18 && size<=24);
    bits=size;items=calloc((U)1<<size,sizeof(Cell));
    REQUIRE(items);
    len=0;
    return 0;
}
API int apply(const Term*t,int n,const byte*E,int m){
    for(int i=0;i<n;i++){
        int b=t[i].n;
        byte h[8];REQUIRE(b+m<=8 && b);
        memcpy(h,t[i].h,b);
        REQUIRE(!product_end(h,b,E,m,t[i].c));
    }
    return len;
}
API int summarize(double*out,U*stats){
    int N0=0;
    for(int i=0;i<(1<<bits);i++){
        if(!items[i].tag)continue;
        N0++;
        U key=items[i].tag;
        int n=(key>>56)-1;
        byte h[8];
        for(int j=n-1;j>=0;j--){h[j]=key&127;key>>=7;}
        double p=items[i].amp;
        stats[n]++;
        if(!n){out[0]=p;continue;}
        double var=1,lambda=0;
        int st=0,check=0;
        REQUIRE(minimum(h,n,&st)==pack(h,n) && st);
        for(int j=0,z=1;j<n;j++){
            z=j&&h[j]==h[j-1]?1+z:1;
            check+=w[h[j]];
            var*=z*500./s[h[j]];
            lambda+=s[h[j]]/500.;
        }
        REQUIRE(!check);
        double v=p*p*var*st/48;
        out[n]+=v;out[n+9]+=v*lambda;out[n+18]+=v*lambda*lambda;
    }
    free(items);items=NULL;
    REQUIRE(N0==len);
    return N0;
}
