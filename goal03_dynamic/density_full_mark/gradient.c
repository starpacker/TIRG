/* Keep the derivative direction on surviving pre-terminal slots.
   z_H is scalar until the marked (unpaired early) slot is subtracted. */
#include "../density_oct/basis.c"
typedef struct{byte n,h[7];double c;} Term;
typedef struct{U tag;double all,early[8];} Cell;
static int len;
static Cell *items;
static int *heads;
static inline int address(U tag){
    U i=(tag*11400714819323198485ULL)>>41;
    while(heads[i] && items[heads[i]].tag!=tag)i=(i+1)&8388607;
    return i;
}
static int accumulate(const byte*h,int n,int nb,double coeff){
    if(!n)return 0;
    int st=0;U key=minimum(h,n,&st);
    U tag=key|((U)n<<56);
    int pos=address(tag);
    if(!heads[pos]){
        REQUIRE(len<2100000);
        heads[pos]=++len;items[len].tag=tag;
    }
    Cell*c=items+heads[pos];
    c->all+=coeff;
    if(!nb)return 0;
    byte a[8];
    for(int i=n-1;i>=0;i--){a[i]=key&127;key>>=7;}
    U mask=0;
    for(int i=0;i<n;i++)if(first[h[i]]==a[0])mask|=move[h[i]];
    int hits=0;
    while(mask){
        int t=__builtin_ctzll(mask);mask&=mask-1;
        byte v[8];
        for(int i=0;i<n;i++){
            int j=i,x=action[t][h[i]];
            while(j && v[j-1]>x){v[j]=v[j-1];j--;}
            v[j]=x;
        }
        if(memcmp(v,a,n))continue;
        hits++;
        for(int i=n-nb;i<n;i++){
            int k=action[t][h[i]],count=0;
            for(int j=0;j<n;j++)count+=a[j]==k;
            REQUIRE(count>0);
            for(int j=0;j<n;j++)if(a[j]==k)c->early[j]+=coeff/(st*count);
        }
        if(hits==st)break;
    }
    REQUIRE(hits==st);
    return 0;
}
static int insert_end(byte*h,int n,const byte*E,int m,int nb,double amp){
    if(!m)return accumulate(h,n,nb,amp);
    REQUIRE(n<8);
    int x=E[0];
    h[n]=x;
    REQUIRE(!insert_end(h,n+1,E+1,m-1,nb+1,amp));
    int cnt=0,first=-1;
    for(int i=0;i<n-nb;i++)if(h[i]+x==122){cnt++;first=i;}
    if(cnt){
        byte z[8];memcpy(z,h,first);memcpy(z+first,h+first+1,n-first-1);
        REQUIRE(!insert_end(z,n-1,E+1,m-1,nb,amp*cnt*500./s[x]));
    }
    return 0;
}
API int begin(void){
    heads=calloc(8388608,sizeof(int));items=calloc(2100001,sizeof(Cell));
    REQUIRE(items && heads);
    return 0;
}
API int apply(const Term*t,int n,const byte*E,int m){
    for(int i=0;i<n;i++){
        int b=t[i].n;
        byte h[8];REQUIRE(b+m<=8 && b);
        memcpy(h,t[i].h,b);
        REQUIRE(!insert_end(h,b,E,m,0,t[i].c));
    }
    return len;
}
static double *src;
static int add_source(const byte*buf,int n,double x){
    int st;
    U key=minimum(buf,n,&st);
    REQUIRE(key==pack(buf,n));
    int j=heads[address(((U)n<<56)|key)];
    REQUIRE(j && !src[j]);
    src[j]=x;return 0;
}
API int base(const char*const*names,const byte*extra,int n){
    src=calloc(2100001,8);REQUIRE(src);
    for(int j=6;j<=8;j++){
        FILE*f=fopen(names[j-6],"rb");REQUIRE(f);
        byte h[24];
        while(fread(h,24,1,f)){
            I z;memcpy(&z,h+8,16);
            REQUIRE(!add_source(h,j,z/1.e18));
        }
        REQUIRE(feof(f)&&!fclose(f));
    }
    for(int i=0;i<n;i++){
        const byte*p=extra+16*i;
        double z;memcpy(&z,p+8,8);
        int m=p[7]==255?6:8;
        if(m==6 && p[6]!=255)m++;
        REQUIRE(!add_source(p,m,z));
    }
    return 0;
}
API int summary(double*out,U*stats,const char*name){
    FILE*dest=fopen(name,"wbx");REQUIRE(dest);
    for(int i=1;i<=len;i++){
        Cell*c=items+i;
        U tag=c->tag;int n=tag>>56,st=0;
        byte h[8]={0};
        for(int j=n-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
        REQUIRE(minimum(h,n,&st)==pack(h,n));
        double var=st/48.,lambda=0;
        int sum=0;
        for(int j=0,t=1;j<n;j++){
            t=j && h[j]==h[j-1]?t+1:1;
            lambda+=s[h[j]]/500.;var*=t*500./s[h[j]];sum+=w[h[j]];
        }
        REQUIRE(!sum);
        double x=src[i],g=c->all;
        if(n>=6)REQUIRE(x);
        double *p=out+10*n;
        p[0]+=var*g*g;
        p[1]+=var*lambda*x*x;
        p[2]+=var*lambda*g*g;
        p[3]+=var*lambda*(x+g)*(x+g);
        double mu=0;
        for(int j=0;j<n;j++){
            double q=s[h[j]]/500.,a=c->early[j],z=x+g-a;
            mu+=q*z;
            p[4]+=var*q*a*a;
            p[5]+=var*q*z*z;
            p[6]+=var*q*(g-a)*(g-a);
            p[7]+=var*q*x*(g-a);
        }
        p[8]+=var*mu*mu/lambda;
        for(int j=0;j<n;j++){
            double q=s[h[j]]/500.,a=x+g-c->early[j]-mu/lambda;
            p[9]+=var*q*a*a;
        }
        stats[n]++;
        REQUIRE(fwrite(c,sizeof(Cell),1,dest)==1 && fwrite(&x,8,1,dest)==1);
    }
    free(heads);free(items);free(src);
    REQUIRE(!fclose(dest));
    return 0;
}
