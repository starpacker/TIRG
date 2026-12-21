/* Derivative-survival replay. No floating arithmetic is performed. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint64_t U;
typedef unsigned char B;
typedef __int128 I;
#define CHECK(z) do{if(!(z))return -__LINE__;}while(0)
#define CALL(z) do{int rc=(z);if(rc)return rc;}while(0)
enum {N=2100000,M=1<<22};
typedef struct {U word,rad;I value[8],stat;} Cell;
static int *table,rows;
static Cell *cells;
static B group[48][123],least[123];
static int s[123];
static U counts[7][9];
static inline I mag(I x){return x<0?-x:x;}
static inline int index_of(U k){
    int j=(k*0xd6e8feb86659fd93ULL)>>42;
    while(table[j]&&cells[table[j]].word!=k)j=(j+1)&(M-1);
    return j;
}
static inline U key_of(const B*h,int n){
    U k=0;for(int i=0;i<n;i++)k=(k<<7)|h[i];
    return k+((U)n<<56);
}
static inline void parse(U k,int n,B*h){
    for(int i=n-1;i>=0;i--){h[i]=k&127;k>>=7;}
}
API int start(const char*filename,const B*a,const int*q,const int*mom){
    memcpy(group,a,sizeof(group));memcpy(s,q,sizeof(s));
    for(int i=0;i<123;i++){
        least[i]=123;
        for(int u=0;u<48;u++)if(least[i]>group[u][i])least[i]=group[u][i];
    }
    table=calloc(M,sizeof(int));cells=calloc(N,sizeof(Cell));
    CHECK(table && cells);
    FILE*f=fopen(filename,"rb");CHECK(f);
    B w[88];
    while(fread(w,1,88,f)==88){
        U k;memcpy(&k,w,8);
        int n=k>>56;
        CHECK(n>0 && n<=8);
        B t[8];parse(k,n,t);
        CHECK(key_of(t,n)==k);
        for(int i=0;i<n;i++)CHECK(t[i]<123 && (!i||t[i-1]<=t[i]));
        int sum=0;for(int i=0;i<n;i++)sum+=mom[t[i]];
        CHECK(!sum);
        int p=index_of(k);CHECK(!table[p] && rows+1<N);
        table[p]=++rows;cells[rows].word=k;
        counts[0][n]++;
    }
    CHECK(feof(f)&&!fclose(f));return 0;
}
API int put_source(const B*source,int n,int size,int other){
    for(int i=0;i<size;i++){
        const B*v=source+i*24;
        U k=key_of(v,n);
        int p=table[index_of(k)];
        CHECK(p>0 && cells[p].stat==0 && n>=6 && n<=8);
        I x;memcpy(&x,v+8,16);
        CHECK(x>-((I)1<<85) && x<((I)1<<85));
        if(!other){
            /* Midpoint (x+1)*2^70/10^18, truncating toward zero. */
            x++;
            const I d=3814697265625LL,m=(I)1<<52;
            x=(x/d)*m+((x%d)*m)/d;
        }
        CHECK(x);
        cells[p].stat=x;
        counts[1+other][n]++;
    }
    return 0;
}
static int append(const B*h,int n,int active,I x,U r){
    if(!n){counts[3][0]++;return 0;}
    int min0=123;
    for(int i=0;i<n;i++)if(least[h[i]]<min0)min0=least[h[i]];
    U best=~0ULL;
    int nbest=0,total[8]={0};
    for(int a=0;a<48;a++){
        const B*act=group[a];
        int can=0;
        for(int i=0;i<n;i++)can|=act[h[i]]==min0;
        if(!can)continue;
        /* Low bit tracks the origin. Stable or unstable tie order is immaterial. */
        B t[8];
        for(int i=0;i<n;i++){
            int c=act[h[i]]*2+(i<active),j=i;
            while(j && t[j-1]>c){t[j]=t[j-1];j--;}
            t[j]=c;
        }
        U z=(U)n<<56;
        for(int i=0;i<n;i++)z|=(U)(t[i]>>1)<<(7*(n-i-1));
        if(z>best)continue;
        if(z<best){best=z;nbest=0;memset(total,0,sizeof(total));}
        nbest++;
        for(int i=0;i<n;i++)total[i]+=t[i]&1;
    }
    CHECK(nbest>0 && 48%nbest==0);
    int j=table[index_of(best)];CHECK(j>0);
    Cell*c=cells+j;
    if(!c->rad)counts[4][n]++;
    CHECK(!__builtin_add_overflow(c->rad,r+1,&c->rad));
    B v[8];parse(best,n,v);
    int sum=0;
    for(int i=0,end;i<n;i=end){
        int num=total[i];
        end=i+1;
        while(end<n && v[end]==v[i])num+=total[end++];
        int den=nbest*(end-i);sum+=num;
        CHECK(num>=0&&num<=den);
        I w=x*num/den;
        for(int k=i;k<end;k++)CHECK(!__builtin_add_overflow(c->value[k],w,&c->value[k]));
    }
    CHECK(sum==nbest*active);
    counts[3][n]++;
    return 0;
}
/* H first contains active slots, then the unpaired early slots. */
static int cross(const B*h,int a,int b,const B*E,int m,I x,U r){
    int n=a+b;
    if(!m)return append(h,n,a,x,r);
    B t[8];
    int i=E[0];
    CHECK(n<8 && s[i]>=5987 && r<((U)1<<48));
    memcpy(t,h,n);t[n]=i;
    CALL(cross(t,a,b+1,E+1,m-1,x,r));
    int pos=0,cnt=0;
    for(int j=0;j<a;j++)if(h[j]+i==122){pos=j;cnt++;}
    if(cnt){
        memcpy(t,h,pos);
        memcpy(t+pos,h+pos+1,n-pos-1);
        I u=x*(500*cnt)/s[i];
        U w=(r*(500*cnt)+s[i]-1)/s[i]+1;
        CALL(cross(t,a-1,b,E+1,m-1,u,w));
    }
    return 0;
}
API int feed(const B*raw,int size,const B*E,int m){
    for(int i=0;i<size;i++){
        const B*h=raw+32*i;
        CHECK(h[0]>=1 && h[0]+m<=8);
        I x;U r;
        memcpy(&x,h+8,16);memcpy(&r,h+24,8);
        CHECK(x>-((I)1<<108) && x<((I)1<<108) && r<((U)1<<58));
        CALL(cross(h+1,h[0],0,E,m,x/65536,(r+65535)/65536+1));
    }
    return 0;
}
static int decode(const B*p,I*x){
    U v;memcpy(&v,p,8);
    U f=v&((1ULL<<52)-1);
    int e=(v>>52)&2047;
    CHECK(e<2047);
    if(e)f+=1ULL<<52;else e=1;
    int shift=e-1023-52+70;
    CHECK(shift<=47);
    if(shift>=0)*x=(I)f<<shift;
    else *x=shift<=-53?0:f>>(-shift);
    if(v>>63)*x=-*x;
    return 0;
}
static I squared[6][9],largest[6][9];
static int add_bound(int t,int n,I error,U var,int q){
    CHECK(error>=0 && error<((I)1<<70));
    if(error>largest[t][n])largest[t][n]=error;
    I v=(error+1023)/1024,y;
    CHECK(!__builtin_mul_overflow(v,v,&y));
    CHECK(!__builtin_mul_overflow(y,q,&y));
    CHECK(!__builtin_mul_overflow(y,var,&y));
    CHECK(!__builtin_add_overflow(squared[t][n],y,&squared[t][n]));
    return 0;
}
API int finish(const char*filename,B*out,U*stats){
    FILE*f=fopen(filename,"rb");CHECK(f);
    for(int p=1;p<=rows;p++){
        B w[88];CHECK(fread(w,1,88,f)==88);
        Cell*c=cells+p;
        U tag;memcpy(&tag,w,8);CHECK(tag==c->word && c->rad);
        int n=tag>>56;
        CHECK((n>=6)==!!c->stat);
        B h[8];parse(tag,n,h);
        I z,d;
        CALL(decode(w+80,&z));
        CALL(decode(w+8,&d));
        U var=1ULL<<38;
        int mult=0;
        for(int j=0;j<n;j++){
            mult=(j && h[j]==h[j-1])?mult+1:1;
            var=(var*mult*500+s[h[j]]-1)/s[h[j]];
        }
        I estat=n>=6?mag(z-c->stat)+1183:0;
        if(n<6){U u;memcpy(&u,w+80,8);CHECK(!u);}
        for(int j=0;j<n;j++){
            I a;CALL(decode(w+16+8*j,&a));
            CHECK(c->value[j]>-((I)1<<108) && c->value[j]<((I)1<<108));
            I edyn=mag(d-a-c->value[j])+c->rad+2;
            I round=((mag(z)+mag(d)+mag(a)+3)>>51)+2;
            int q=s[h[j]];
            CALL(add_bound(0,n,edyn,var,q));
            CALL(add_bound(1,n,estat,var,q));
            CALL(add_bound(2,n,round,var,q));
            CALL(add_bound(3,n,edyn+estat,var,q));
            CALL(add_bound(4,n,edyn+estat+round,var,q));
            CALL(add_bound(5,n,c->rad+(n>=6?1182:0),var,q));
            counts[5][n]++;
        }
        CHECK(!__builtin_add_overflow(counts[6][n],c->rad,&counts[6][n]));
    }
    CHECK(fgetc(f)==EOF && !fclose(f));
    memcpy(out,squared,sizeof(squared));memcpy(out+sizeof(squared),largest,sizeof(largest));
    memcpy(stats,counts,sizeof(counts));
    free(table);free(cells);
    return 0;
}
