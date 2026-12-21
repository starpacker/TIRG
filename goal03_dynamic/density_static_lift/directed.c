/* Fixed visible output. The parent Wick product has shape P.h + C.K.
   Here h=M-H/2, K=N-K/2. Add the all-visible Wick defect before squaring. */
#include "../density_hodge_product/product.c"
typedef struct {byte n,x[4],pad[3];L a;} Shift;
static int stem,marker;
static Shift shift[128];
static I raw[7][SIZE];
static L words;
static inline int add_one(byte*t,int d){
    I x;L e;
    REQUIRE(!deriv(stem,t,d,&x,&e));
    if(d<=4){
        for(int j=0;j<marker;j++){
            Shift*r=shift+j;
            if(r->n==d&&!memcmp(r->x,t,d)){
                x+=(I)fac[d]*r->a;
                e+=fac[d];
            }
        }
    }
    words++;
    x=(x<0?-x:x)+e;
    REQUIRE(x<((I)1<<58));
    I m=x*x;int div=fac[d];
    for(int j=0,b=1;j<d;j++){
        b=j&&t[j]==t[j-1]?b+1:1;
        div*=b;
        int q=s[t[j]];
        m=m/q*500+(m%q*500+q-1)/q;
    }
    m=(m+div-1)/div;
    int sums[64]={0};byte lengths[64]={0};
    for(int j=0;j<(1<<d);j++){
        if(j){
            int p=j&(j-1);sums[j]=sums[p]+w[t[__builtin_ctz(j)]];lengths[j]=lengths[p]+1;
        }
        I*cell=&raw[lengths[j]][OFFSET+sums[j]];
        REQUIRE(*cell<((I)1<<124));*cell+=m;
    }
    return 0;
}
static int emit(byte*h,int d,int n,int rest){
    if(n==d-2){
        int p=OFFSET+rest;
        for(int j=0;j<np[p];j++){
            if(n&&pa[p][j]<h[n-1])continue;
            h[n]=pa[p][j];h[n+1]=pb[p][j];
            int rc=add_one(h,d);if(rc)return rc;
        }
        return 0;
    }
    for(int v=n?h[n-1]:0;v<123;v++){
        h[n]=v;
        int rc=emit(h,d,n+1,rest-w[v]);if(rc)return rc;
    }
    return 0;
}
API int setup(int k,int nm,Shift*A,int ne,Shift*E,L*diag){
    REQUIRE(sizeof(Shift)==16&&k>=0&&k<123&&ne>=0&&ne<128);
    stem=k;marker=ne;
    memcpy(shift,E,ne*sizeof(Shift));
    memset(K0+B3*k,0,B3*sizeof(L));memcpy(H0[k],diag,123*sizeof(L));
    for(int i=0;i<nm;i++){
        REQUIRE(A[i].n<=3);
        int a=rank4(A[i].x,A[i].n);
        REQUIRE(0<=a&&a<B3&&!K0[k*B3+a]);
        K0[k*B3+a]=A[i].a;
    }
    return 0;
}
API int stream(int d,byte*dst,L*used){
    REQUIRE(d>=1&&d<=6);
    byte h[6]={stem};
    memset(raw,0,sizeof(raw));words=0;
    int rc=d==1?add_one(h,d):emit(h,d,0,w[stem]);if(rc)return rc;
    int j=0;
    for(int l=0;l<=d;l++)for(int i=0;i<SIZE;i++)if(raw[l][i]){
        int z=i-OFFSET;
        REQUIRE(j<50000);
        byte*v=dst+24*j;
        memcpy(v,&l,4);memcpy(v+4,&z,4);memcpy(v+8,&raw[l][i],16);j++;
    }
    used[0]=words;used[1]=j;
    return 0;
}
