/* Insert between the common setup and the two drift walks of density_full_gamma.
   All momenta are explicit. The existing .bin supplies an ordering only. */
enum{ROWS=1900000,NC=1<<19,NR=1<<22};
typedef struct{U key;I val;} Label;
typedef struct{U key,r;I a;} Cell;
static Label label[NC];
static int ids[NC],nlabels,passno;
static Cell table[ROWS];
static int pointers[NR],numrows;
static B group[8][123];static int ns;
static int failure;
static int position(U x){
    int p=(x*11400714819323198485ULL)>>(64-22);
    while(pointers[p] && table[pointers[p]].key!=x)p=(p+1)&(NR-1);
    return p;
}
static inline U minimum(const B*h,int n){
    U best=~0ULL;
    for(int s=0;s<ns;s++){
        B v[8];
        for(int j=0;j<n;j++)insert(v,j,group[s][h[j]]);
        U w=word(v,n);if(w<best)best=w;
    }
    return best;
}
API int start_rows(const B*raw,int n,const B*g,int len){
    CHECK(n>0 && n<ROWS && len>0 && len<=8);
    ns=len;memcpy(group,g,len*123);
    memset(pointers,0,sizeof(pointers));
    for(int j=1;j<=n;j++){
        const B*w=raw+16*(j-1);int k=w[0];
        CHECK(1<=k && k<=7);
        for(int i=1;i<=7;i++)CHECK(i>k?w[i]==255:(w[i]<123&&(i==1||w[i-1]<=w[i])));
        U z=word(w+1,k);
        int p=position(z);CHECK(!pointers[p]);
        table[j]=(Cell){z,0,0};pointers[p]=j;
    }
    numrows=n;
    return 0;
}
static inline int add(const B*h,int n,int q1,int y,int64_t amp,int c){
    CHECK(1<=n && n<=7 && c>=0);
    int z=rate(h,n);
    U key=(U)q1+((U)(lmode?y:z)<<9)+((U)(lmode?z:0)<<18)+((U)c<<27);
    counts[2]++;
    int p=(key*11400714819323198485ULL)>>(64-19);
    while(ids[p] && label[ids[p]].key!=key)p=(p+1)&(NC-1);
    if(!passno){
        if(!ids[p]){
            CHECK(nlabels+1<NC*4/5);
            label[++nlabels].key=key;ids[p]=nlabels;
        }
        return 0;
    }
    CHECK(ids[p]>0);
    int j=pointers[position(minimum(h,n))];
    CHECK(j>0);
    Cell *r=table+j;
    I x;
    CHECK(!__builtin_mul_overflow(label[ids[p]].val,(I)amp,&x));
    CHECK(!__builtin_add_overflow(r->a,x,&r->a));
    CHECK(amp>-INT64_MAX);
    U rad=(U)(amp<0?-amp:amp);
    CHECK(!__builtin_add_overflow(r->r,rad,&r->r));
    return 0;
}
static inline int final_m(const B*h,int n,int j,int q1,int y,int64_t amp,int c){
    if(j==mid)return add(h,n,q1,y,amp,c);
    int x=middle[j],m=cnt(h,n,122-x);
    B a[8];
    if(m){
        int k=0;
        for(int i=0;i<n;i++)if(h[i]!=122-x||i>k)a[k++]=h[i];
        CHECK(k==n-1);
        CHECK(!final_m(a,k,j+1,q1,y,amp*m,c+sym[x]));
    }
    memcpy(a,h,n);insert(a,n,x);
    return final_m(a,n+1,j+1,q1,y,amp,c);
}
static inline int finish(const B*h,int n,int q1,int q2,int64_t amp,int c){
    if(lmode==2)return final_m(h,n,0,q1,rate(h,n),amp,c);
    return add(h,n,q1,q2,amp,c);
}
