/* Signed common-time endpoint after integrating one OU interval. */
#include "/tmp/tirg-active/goal03_dynamic/density_phase_current/graph.c"
typedef int64_t i64;
typedef struct {U name;I value;} Term;
static Term *list;
static int used,capacity;
static unsigned long long attempted;
API unsigned long long all_attempted(void){return attempted;}
#define UNIT ((I)1<<58)
#define RATE ((I)1<<52)
static int cmp(const void*a,const void*b){
    U x=((Term*)a)->name,y=((Term*)b)->name;
    return (x>y)-(x<y);
}
static int emit(byte*H,int n,I x){
    attempted++;if(!x)return 0;
    U key=0;
    if(n){
        int st;
        key=minimum(H,n,&st)|((U)n<<56);
    }
    REQUIRE(used<capacity);
    list[used++]=(Term){key,x};
    return 0;
}
static int products(byte*A,int n,byte*B,int m,int ii,int drop,int mask,I x,int y){
    /* y>0 means the left factor is the endpoint, y<0 means the right. */
    byte h[8];int count=0;
    for(int i=0;i<n;i++)if(!(drop>>i&1))h[count++]=A[i];
    for(int j=0;j<m;j++)if(!(mask>>j&1))h[count++]=B[j];
    I v=x;
    if(y){
        int u=0;
        if(y>0){for(int i=0;i<n;i++)if(!(drop>>i&1))u+=s[A[i]];}
        else {for(int j=0;j<m;j++)if(!(mask>>j&1))u-=s[B[j]];}
        v=-x*u/250;
    }
    int err=emit(h,count,v);if(err)return err;
    for(int i=ii;i<n;i++)for(int j=0;j<m;j++)
        if(!(mask>>j&1)&&A[i]+B[j]==122){
            err=products(A,n,B,m,i+1,drop|(1<<i),mask|(1<<j),x*500/s[A[i]],y);
            if(err)return err;
        }
    return 0;
}
API int core(int n,int m,byte*F,byte*G,i64*X,i64*Y,int cap){
    list=malloc(sizeof(Term)*(size_t)cap);REQUIRE(list);used=0;capacity=cap;attempted=0;
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){
        I w=i?X[2*i]:UNIT,v=j?Y[2*j]:UNIT;
        I k=i?(j?(I)Y[2*j+1]-X[2*i+1]:X[2*i+1]):Y[2*j+1];
        /* F endpoint (i=0) gives -2 alpha f times Ghat; G endpoint the opposite. */
        if(i==0&&j==0)continue;
        I amp=((w*v/UNIT)*k)/RATE;
        byte *A=F+8*i,*B=G+8*j;
        int code=products(A,A[7],B,B[7],0,0,0,amp,i?(j?0:-1):1);
        if(code)return code;
    }
    qsort(list,used,sizeof(Term),cmp);
    return used;
}
API int compress(U*keys,I*coef){
    int t=0;
    for(int i=0;i<used;){
        int j=i;I x=0;
        while(j<used&&list[i].name==list[j].name)x+=list[j++].value;
        if(x){keys[t]=list[i].name;coef[t++]=x;}
        i=j;
    }
    free(list);return t;
}
