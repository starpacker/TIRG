/* Apply the terminal Wick vertex to the marked scalar orbit fields.
   At most 7 output slots are accumulated here. */
#include "../density_oct/basis.c"
typedef struct{U tag;double g,e[8],z;} Field;
typedef struct{U tag;double live,full,updated;} Pair;
static Pair*dict;
static int count,dlo,dhi,as_control;
static U work[9][9];
static double k0,k1,r[123];
static int sq[123];
static inline void emit(byte*h,int n,double a,double b,double t){
    int st;
    U tag=(((U)n+1)<<56)|(n?minimum(h,n,&st):0);
    int i=(tag*11400714819323198485ULL)>>42;
    while(dict[i].tag && dict[i].tag!=tag)i=(i+1)&4194303;
    Pair*z=dict+i;
    if(!z->tag){z->tag=tag;count++;}
    if(as_control)z->updated+=b*t;
    else{z->live+=a*t;z->full+=b*t;}
}
static inline double b2(int x,int i,int j){
    /* The sum of the two inputs with their correct signs has norm |x|. */
    return -.412-.09*(sq[x]-sq[i]-sq[j]);
}
static void vertex(const byte*h,int n,int mask,int m,const double*u,double z){
    int rest=n-m,minb=dlo-rest,maxb=dhi-rest;
    if(minb>4-m||maxb<0)return;
    byte R[8],A[4],J[4];
    int p=OFFSET,k=0,l=0;
    for(int j=0;j<n;j++){
        int x=h[j];
        if((mask>>j)&1){p+=w[x];J[k]=j;A[k++]=x;}
        else R[l++]=x;
    }
    int f=look[p];
    if(minb<=0 && f==61){
        double a=0,b=0;
        for(int j=0;j<m;j++){
            double y=m==1?k0:m==2?k1:m==3?2*b2(A[j],A[(j+1)%3],A[(j+2)%3]):-1.;
            for(int i=0;i<m;i++)if(i!=j)y*=r[A[i]];
            a+=y*u[J[j]];b+=y*(u[J[j]]+z);
        }
        emit(R,rest,a,b,1.);work[n][rest]++;
    }
    if(m>=4 || maxb<1)return;
    if(minb<=1 && f>=0){
        double a=0,b=0;
        for(int j=0;j<m;j++){
            double y=m==1?k1:m==2?2*b2(A[j],A[1-j],f):-1.;
            for(int i=0;i<m;i++)if(i!=j)y*=r[A[i]];
            a+=y*u[J[j]];b+=y*(u[J[j]]+z);
        }
        R[rest]=f;
        emit(R,rest+1,a,b,1.);work[n][rest+1]++;
    }
    if(m>=3 || maxb<2)return;
    if(minb<=2){
        double a=u[J[0]],b=a+z;
        if(m==2){
            a=-a*r[A[1]]-u[J[1]]*r[A[0]];
            b=-b*r[A[1]]-(u[J[1]]+z)*r[A[0]];
        }
        for(int j=0;j<np[p];j++){
            int x=pa[p][j],y=pb[p][j];
            R[rest]=x;R[rest+1]=y;
            emit(R,rest+2,a,b,(m==1?2*b2(A[0],x,y):1.)/(1+(x==y)));
        }
        work[n][rest+2]+=np[p];
    }
    if(m>1 || maxb<3)return;
    double a=u[J[0]];
    for(int i=0;i<123;i++){
        int v=p-w[i];
        R[rest]=i;
        for(int j=0;j<np[v];j++){
            int x=pa[v][j],y=pb[v][j];
            if(x<i)continue;
            R[rest+1]=x;R[rest+2]=y;
            emit(R,rest+3,a,a+z,-1./((1+(x==i))*(1+(y==x)+(y==i))));
            work[n][rest+3]++;
        }
    }
}
static int transform(const Field*t){
    byte h[8];double u[8];
    U v=t->tag;int n=v>>56;
    REQUIRE(n>=1 && n<=8);
    for(int i=n-1;i>=0;i--){
        h[i]=v&127;v>>=7;u[i]=t->g-t->e[i];
    }
    for(int i=0;i<n;i++){
        int I=1<<i;
        vertex(h,n,I,1,u,t->z);
        for(int j=0;j<i;j++){
            int J=I|(1<<j);
            vertex(h,n,J,2,u,t->z);
            for(int k=0;k<j;k++){
                int K=J|(1<<k);
                vertex(h,n,K,3,u,t->z);
                if(n-4<=dhi && n-4>=dlo)
                    for(int l=0;l<k;l++)vertex(h,n,K|(1<<l),4,u,t->z);
            }
        }
    }
    return 0;
}
API int start(const char*path,int lo,int hi,U*stats){
    REQUIRE(lo>=0 && hi<=7 && lo<=hi);
    dlo=lo;dhi=hi;count=as_control=0;
    dict=calloc(4194304,sizeof(Pair));REQUIRE(dict);
    memset(work,0,sizeof(work));
    k0=-.824-.824*.824*.824/6;k1=1.974-.824*.824/2;
    for(int i=0;i<123;i++){
        sq[i]=(s[i]-1487)/4500;r[i]=500./s[i];
        k0+=(.18*sq[i]-.412)*r[i];k1-=.5*r[i];
    }
    REQUIRE(sq[61]==0 && sizeof(Field)==88);
    FILE*f=fopen(path,"rb");REQUIRE(f);
    Field t;
    while(fread(&t,88,1,f))REQUIRE(!transform(&t));
    REQUIRE(feof(f) && !fclose(f));
    memcpy(stats,work,sizeof(work));
    return count;
}
API int update(const Field*t,int n){
    as_control=1;dlo=6;
    for(int i=0;i<n;i++)REQUIRE(!transform(t+i));
    return count;
}
API int export_table(Pair*dest,int n){
    REQUIRE(n==count);
    for(int i=0;i<4194304;i++)if(dict[i].tag){
        *dest=dict[i];dest->tag-=1ULL<<56;dest++;
    }
    free(dict);
    return 0;
}
