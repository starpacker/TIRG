/* Rank-eight spectator pair norm before final symmetrization. */
#include "drive.c"
typedef struct{U key;double u,v;} Entry;
static Entry*table;
static int length;
static inline int put(const byte*h,double u,double v){
    int st;
    U key=minimum(h,6,&st)+1;
    U i=(key*11400714819323198485ULL)>>39;
    while(table[i].key && table[i].key!=key)i=(i+1)&33554431;
    if(!table[i].key){REQUIRE(++length<28500000);table[i].key=key;}
    table[i].u+=u;table[i].v+=v;
    return 0;
}
API int lateral(const char*file,double*out){
    length=0;
    table=calloc(33554432,sizeof(Entry));REQUIRE(table);
    k1=1.974-.824*.824/2;
    for(int i=0;i<123;i++){
        sq[i]=(s[i]-1487)/4500;r[i]=500./s[i];k1-=.5*r[i];
    }
    FILE*f=fopen(file,"rb");REQUIRE(f);
    Field t;double diag=0;
    while(fread(&t,88,1,f)){
        U tag=t.tag;
        int n=tag>>56;
        if(n<7)continue;
        byte h[8];double u[8];
        for(int j=n-1;j>=0;j--){h[j]=tag&127;tag>>=7;u[j]=t.g+t.z-t.e[j];}
        if(n==8){
            int st;
            REQUIRE(minimum(h,8,&st)==pack(h,8));
            double a=0,m=st/48.,total=0;
            for(int i=0,j=0;i<8;i++){
                a+=u[i];j=i&&h[i]==h[i-1]?j+1:1;
                m*=j*r[h[i]];total+=1/r[h[i]];
            }
            diag+=k1*k1*a*a*m/total;
        }
        for(int j=0;j<n;j++){
            byte a[8];
            memcpy(a,h,j);memcpy(a+j,h+j+1,n-1-j);
            if(n==7){REQUIRE(!put(a,u[j],0));continue;}
            for(int k=0;k<j;k++){
                byte b[6];
                memcpy(b,a,k);memcpy(b+k,a+k+1,6-k);
                REQUIRE(!put(b,0,-.5*(u[j]*r[h[k]]+u[k]*r[h[j]])));
            }
        }
    }
    REQUIRE(feof(f)&&!fclose(f));
    double sum[4]={0};
    for(U i=0;i<33554432;i++)if(table[i].key){
        Entry p=table[i];U tag=p.key-1;
        byte h[6];
        for(int j=5;j>=0;j--){h[j]=tag&127;tag>>=7;}
        int st;
        REQUIRE(minimum(h,6,&st)==p.key-1);
        double var=56.*st/48.,lambda=0;
        int w0=OFFSET;
        for(int j=0,b=1;j<6;j++){
            b=j&&h[j]==h[j-1]?b+1:1;
            var*=b*r[h[j]];lambda+=1/r[h[j]];w0-=w[h[j]];
        }
        int x=look[w0];
        REQUIRE(p.u==0||x>=0);
        for(int k=0;k<np[w0];k++){
            int j=pa[w0][k],l=pb[w0][k];
            double coeff=var*r[j]*r[l]*(2-(j==l))/(lambda+1/r[j]+1/r[l]);
            double a=x<0?0:p.u*b2(x,j,l);
            sum[0]+=coeff*a*a;sum[1]+=coeff*p.v*p.v;sum[2]+=coeff*a*p.v;
            sum[3]+=coeff*(a+p.v)*(a+p.v);
        }
    }
    free(table);
    memcpy(out,sum,sizeof(sum));out[4]=diag;
    return length;
}
