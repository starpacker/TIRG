#undef NDEBUG
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned char U;
typedef int64_t I;
typedef __int128 W;
typedef struct {W x,e;} Cell;
typedef struct {int v;uint16_t e,j;} Part;
typedef struct {int v;uint16_t e; U i,j;} Tag;
static const int M=11000;
static int C[130][5], mom[123], *offset,*assign,norb,nwords;
static U rank2[123][123],p2[22001][65][2],size[22001];
static const U *group;
static inline int fact(const U*t,int n){
    int m=1,s=1;
    for(int i=1;i<n;i++){s=t[i]==t[i-1]?s+1:1;m*=s;}
    return m;
}
static inline int code(const U*t,int n){
    int a=0;
    for(int i=0;i<n;i++)a+=C[t[i]+i][i+1];
    return a;
}
#define CMP(a,b) {if(a>b){U tmp=a;a=b;b=tmp;}}
static inline int lookup(const U*h){
    int z=code(h,4);
    return offset[z]+rank2[h[4]][h[5]];
}
static inline int output(U a,U b,U c,U d,U e,U f){
    // merge ordered 3+3 by an odd-even merge.
    CMP(a,d);CMP(b,e);CMP(c,f);CMP(b,d);CMP(c,e);CMP(c,d);
    int z=C[a][1]+C[b+1][2]+C[c+2][3]+C[d+3][4];
    int r=assign[offset[z]+rank2[e][f]];
    assert(a<=b&&b<=c&&c<=d&&d<=e&&e<=f&&r>=0&&r<norb);
    return r;
}
static inline int cmp6(const U*a,const U*b){
    for(int j=0;j<6;j++)if(a[j]!=b[j])return a[j]-b[j];return 0;
}
static inline void transform(const U*x,U*y,int n,int g){
    for(int i=0;i<n;i++){
        int k=group[123*g+x[i]],j=i;
        while(j>0&&y[j-1]>k){y[j]=y[j-1];j--;}
        y[j]=k;
    }
}
static inline int weight(const U*h,int n){
    // First four group elements fix the camera. Return orbit size at a representative and zero away.
    int reps=1;
    for(int i=1;i<4;i++){
        U y[6];
        transform(h,y,n,i);
        int z=memcmp(h,y,n);
        if(z>0)return 0;
        if(z==0)reps++;
    }
    assert(4%reps==0);
    return 4/reps;
}
#define ALLOC(p,n,type) type*p=calloc(n,sizeof(type));assert(p)
int setup(const int*s,const U*g,U*labels,int*mass){
    group=g;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    for(int i=0;i<123;i++){
        mom[i]=s[i];assert(mom[i]==-s[122-i]&&abs(s[i])<3200);
        for(int j=i;j<123;j++){
            int p=M+s[i]+s[j];
            int k=size[p]++;
            assert(k<65);
            rank2[i][j]=k;
            p2[p][k][0]=i;p2[p][k][1]=j;
        }
    }
    offset=malloc(C[126][4]*sizeof(int));
    int total=0;
    // First enumerate nondecreasing sextuples via the last two momenta.
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++)for(int d=c;d<123;d++){
        int p=M-s[a]-s[b]-s[c]-s[d];
        int z=C[a][1]+C[b+1][2]+C[c+2][3]+C[d+3][4];
        if(p<0||p>22000){offset[z]=-100;continue;}
        int l=size[p];while(l&&p2[p][l-1][0]>=d)l--;
        offset[z]=total-l;total+=size[p]-l;
    }
    nwords=total;
    assign=malloc(total*sizeof(int));assert(assign);
    memset(assign,255,total*sizeof(int));norb=0;
    int covered=0;
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++)for(int d=c;d<123;d++){
        int p=M-s[a]-s[b]-s[c]-s[d];
        if(p<0||p>22000)continue;
        U h[6]={a,b,c,d};
        for(int t=size[p]-1;t>=0 && p2[p][t][0]>=d;t--){
            h[4]=p2[p][t][0];h[5]=p2[p][t][1];
            if(assign[lookup(h)]>=0)continue;
            assert(norb<350000);
            U *rep=labels+6*norb;
            memcpy(rep,h,6);
            for(int j=0;j<48;j++){
                U w[6];transform(h,w,6,j);
                int k=lookup(w);
                assert(k>=0&&k<total);
                if(assign[k]<0){assign[k]=norb;mass[norb]++;covered++;}
                else assert(assign[k]==norb);
                if(cmp6(w,rep)<0)memcpy(rep,w,6);
            }
            assert(mass[norb]&&48%mass[norb]==0);
            norb++;
        }
    }
    assert(covered==total);
    fprintf(stderr,"%d words, %d orbits\n",total,norb);fflush(stderr);
    return norb;
}
static int n[7];
static const U* H[7];
static const int *v[2][7],*e[2][7];
static Cell*result[2];
static inline int lookup_h(int d,U*r) {
    int a=0,b=n[d];
    while(a<b){
        int j=(a+b)/2;
        int t=memcmp(H[d]+d*j,r,d);
        if(!t)return j;
        if(t<0)a=j+1;else b=j;
    }
    return -1;
}
static inline void put(Cell*p,I m,I x,I y,I a,I b) {
    p->x+=(W)m*x*y;
    p->e+=(W)m*(llabs(x)*b+llabs(y)*a+a*b);
}
static void small(int j,int r) {
    int d=j+r,b=6-j+r,N=C[122+r][r];
    ALLOC(off,N+1,int);
    int length=n[d]*C[d][j];assert(length>0&&length<180000);
    ALLOC(index,length,int);
    ALLOC(tag,length,uint16_t);
    for(int pass=0;pass<=1;pass++){
        for(int i=0;i<n[d];i++){
            const U*w=H[d]+d*i;
            for(int mask=0;mask<(1<<d);mask++)if(__builtin_popcount(mask)==j){
                U a[2]={0,0},t[2];int x=0,y=0;
                for(int l=0;l<d;l++)if((mask>>l)&1)a[x++]=w[l];else t[y++]=w[l];
                const int at=code(t,r);
                if(!pass)off[at]++;
                else{
                    int k=--off[at];
                    index[k]=i;tag[k]=(122-a[0])*128+(122-a[1]);
                }
            }
        }
        if(!pass){
            for(int i=1;i<=N;i++)off[i]+=off[i-1];
            assert(off[N]==length);
        }
    }
    long long steps=0;
    for(int i=0;i<n[b];i++){
        const U*w=H[b]+b*i;
        int wt=weight(w,b);if(!wt)continue;
        for(int mask=0;mask<(1<<b);mask++)if(__builtin_popcount(mask)==r){
            U a[6],t[2];int x=0,y=0;
            for(int l=0;l<b;l++)if((mask>>l)&1)t[y++]=w[l];else a[x++]=w[l];
            const int at=code(t,r);
            I m=2*wt*fact(t,r);
            for(int k=off[at];k<off[at+1];k++){
                U p=a[3],q,r0;
                if(j==2){q=tag[k]%128;r0=tag[k]/128;CMP(p,q);CMP(q,r0);}
                else if(j==1){q=a[4];r0=tag[k]/128;CMP(q,r0);CMP(p,q);}
                else{q=a[4];r0=a[5];}
                int dest=output(a[0],a[1],a[2],p,q,r0);
                for(int u=0;u<2;u++){
                    int kk=index[k];
                    put(&result[u][dest],m,v[u][d][kk],v[u][b][i],e[u][d][kk],e[u][b][i]);
                }
                steps++;
            }
        }
    }
    fprintf(stderr,"small %d,%d %lld\n",j,r,steps);fflush(stderr);
    free(off);free(index);free(tag);
}
