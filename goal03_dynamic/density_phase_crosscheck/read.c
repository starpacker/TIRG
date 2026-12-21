/* Independent integer checks. Stream the band into a key->entries hash,
   then consume the high-rank source in the opposite order to the generator. */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define VERIFY(x) do{if(!(x))return __LINE__;}while(0)
typedef uint8_t byte;
typedef uint64_t U;
typedef int64_t L;
typedef __int128 I;
enum{N=7959, CAP=1<<23, MAX=5500000};
typedef struct {U key;int head;} Field;
typedef struct {L q;int a,tail;} Link;
static Field *cache;
static Link *cols;
static int nreg;
static I sum[9][73][4],rhs[N],total2;
static L touched[9],images[9],records;
static U prev;
static Field *find(U k){
    U a=k;
    a^=a>>30;
    a*=0xbf58476d1ce4e5b9ULL;
    a^=a>>27;
    a*=0x94d049bb133111ebULL;
    a^=a>>31;
    U h=a&(CAP-1);
    while(cache[h].key&&cache[h].key!=k)h=(h+1)&(CAP-1);
    return cache+h;
}
API int setup(void){
    cache=calloc(CAP,sizeof(Field));cols=calloc(MAX,sizeof(Link));
    VERIFY(cache&&cols);return 0;
}
API int release(void){free(cache);free(cols);return 0;}
API int accept(int n,const byte*r){
    for(int i=0;i<n;i++,r+=32){
        L col,q;memcpy(&col,r+16,8);memcpy(&q,r+24,8);
        VERIFY(col&&col>=-N&&col<=N&&q>-(1LL<<48)&&q<(1LL<<48));
        total2+=(I)q*q;records++;
        int count=0;
        while(count<15&&r[1+count])count++;
        int d=r[0]+count;
        if(d!=7&&d!=8)continue;
        U code=0;int left=r[0];
        for(int j=1;j<=count;j++){
            VERIFY(r[j]<=123&&r[j]!=62&&(!j||j==1||r[j]>=r[j-1]));
            while(left&&r[j]>62){code=(code<<7)+61;left--;}
            code=(code<<7)+r[j]-1;
        }
        while(left-->0)code=(code<<7)+61;
        code|=(U)d<<56;
        Field *o=find(code);
        for(int j=o->head;j;j=cols[j].tail)VERIFY(col!=cols[j].a);
        o->key=code;
        VERIFY(++nreg<MAX);
        cols[nreg]=(Link){q,(int)col,o->head};o->head=nreg;
    }
    return 0;
}
/* Bit-exact truncation of binary64 times 2^46, subnormals round to zero. */
static L fixed(const byte*b){
    U z;memcpy(&z,b,8);
    int e=(int)((z>>52)&2047);
    if(e>=1026)abort();
    if(e+46<1023)return 0;
    L m=(L)((z&((((U)1)<<52)-1))|(((U)1)<<52));
    L x=m>>(1023+52-46-e);
    return z>>63?-x:x;
}
API int readrows(int n,int d,const byte*row,const int*rate,const L*scale){
    for(int i=0;i<n;i++,row+=72){
        int kinetic=0;U code=0;
        for(int j=0;j<d;j++){
            VERIFY(row[j]<123&&(j==0||row[j]>=row[j-1]));
            kinetic+=rate[row[j]];
            code=(code<<7)+row[j];
        }
        code|=(U)d<<56;
        VERIFY(code>prev);prev=code;
        int f;memcpy(&f,row+8,4);
        VERIFY(f==d*1487+4500*kinetic&&row[12]&&48%row[12]==0);
        VERIFY(d!=7||row[7]==128);
        images[d]+=row[12];
        L t=fixed(row+32),r=fixed(row+16);
        I *w=sum[d][kinetic];
        w[0]+=(I)t*t; w[1]+=(I)t*r; w[2]+=(I)r*r; w[3]++;
        Field *slot=find(code);
        if(!slot->key)continue;
        VERIFY(slot->head>0);
        L root=scale[kinetic];
        VERIFY(root>-(1LL<<53)&&root<(1LL<<53));
        I v=(I)t*root;
        L y=v>=0?(L)(v>>48):-(L)((-v)>>48);
        VERIFY(y>-(1LL<<54)&&y<(1LL<<54));
        for(int u=slot->head;u;u=cols[u].tail){
            int c=cols[u].a;
            VERIFY((c>0)==(f<72000));
            rhs[abs(c)-1]+=(I)cols[u].q*y;
            touched[d]++;
        }
        slot->head=-1;
    }
    return 0;
}
API int finish(I*out){
    VERIFY(nreg==touched[7]+touched[8]);
    *out++=records;*out++=total2;
    for(int d=7;d<=8;d++){
        *out++=images[d];*out++=touched[d];
        for(int j=0;j<=9*d;j++)for(int k=0;k<4;k++)*out++=sum[d][j][k];
    }
    memcpy(out,rhs,sizeof(rhs));
    return 0;
}
API int matrix(int i0,int n,L*lower,L*X,I*R){
    VERIFY(0<=i0&&i0+n<=N);
    for(int i=i0;i<i0+n;i++,lower+=N){
        for(int j=i+1;j<N;j++)VERIFY(lower[j]==0);
        for(int j=0;j<=i;j++){
            L c=lower[j];
            VERIFY(c>-(1LL<<46)&&c<(1LL<<46));
            for(int k=0;k<6;k++){
                R[6*i+k]+=(I)c*X[6*j+k];
                if(i!=j)R[6*j+k]+=(I)c*X[6*i+k];
            }
        }
    }
    return 0;
}
