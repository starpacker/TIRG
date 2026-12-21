/* Enumerate the complete translation-invariant eighth Wick rank.
   For a sorted least word every prefix is also least on its orbit. */
#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char byte;
typedef uint64_t U;
typedef __int128 I;
enum {N=31142228,OFFSET=85000,SIZE=170001};
#define REQUIRE(x) do{if(!(x))return -__LINE__;}while(0)
static byte action[48][123],first[123],pa[SIZE][64],pb[SIZE][64],np[SIZE];
static U move[123];
static int w[123],s[123],look[SIZE];
static inline U pack(const byte*h,int n){
    U key=0;
    for(int i=0;i<n;i++)key=(key<<7)|h[i];
    return key;
}
static inline U minimum(const byte*h,int n,int *stab){
    U mask=0;int best=123;
    for(int i=0;i<n;i++){
        int a=h[i];
        if(best>first[a]){best=first[a];mask=0;}
        if(best==first[a])mask|=move[a];
    }
    int fixed=0;U key=UINT64_MAX;
    while(mask){
        int r=__builtin_ctzll(mask);
        mask&=mask-1;
        byte b[8];
        for(int i=0;i<n;i++){
            byte x=action[r][h[i]];
            int j=i;
            while(j && b[j-1]>x){b[j]=b[j-1];--j;}
            b[j]=x;
        }
        U v=pack(b,n);
        if(v<key){key=v;fixed=1;}
        else fixed+=(v==key);
    }
    *stab=fixed;
    return key;
}
API int init(const int*codes,const int*rates,const byte*g){
    memcpy(action,g,sizeof(action));memcpy(w,codes,sizeof(w));memcpy(s,rates,sizeof(s));
    for(int u=0;u<SIZE;u++){look[u]=-1;np[u]=0;}
    for(int i=0;i<123;i++){
        REQUIRE(abs(w[i])<=13000 && s[i]>=1487 && s[i]<=41987);
        REQUIRE(look[w[i]+OFFSET]<0);
        look[w[i]+OFFSET]=i;
        first[i]=123;move[i]=0;
        for(int r=0;r<48;r++){
            int a=action[r][i];REQUIRE(a<123);
            if(first[i]>a){first[i]=a;move[i]=0;}
            if(first[i]==a)move[i]|=(U)1<<r;
        }
    }
    for(int i=0;i<123;i++)for(int j=i;j<123;j++){
        int p=OFFSET+w[i]+w[j];
        int k=np[p]++;
        REQUIRE(k<64);
        pa[p][k]=i;pb[p][k]=j;
    }
    return 0;
}
static U totals[12];
static FILE *six,*eight;
static int visit(byte*h,int n,int sum){
    totals[n]++;
    if(n<6){
        for(int i=n?h[n-1]:0;i<123;i++){
            if(n?first[i]<h[0]:first[i]!=i)continue;
            int p=sum+w[i];
            if(n==5 && !np[OFFSET-p])continue;
            h[n]=i;
            int stab;
            if(n && minimum(h,n+1,&stab)!=pack(h,n+1))continue;
            int rc=visit(h,n+1,p);
            if(rc)return rc;
        }
        return 0;
    }
    int p=OFFSET-sum;
    REQUIRE(np[p]>0);
    int stabilizer;
    REQUIRE(minimum(h,6,&stabilizer)==pack(h,6) && stabilizer>0 && 48%stabilizer==0);
    byte rec[8];memcpy(rec,h,6);rec[6]=48/stabilizer;rec[7]=np[p];
    REQUIRE(fwrite(rec,8,1,six)==1);
    totals[9]+=np[p];
    totals[10]+=(48/stabilizer)*np[p];
    for(int k=0;k<np[p];k++){
        int a=pa[p][k],b=pb[p][k];
        if(a<h[5] || first[a]<h[0] || first[b]<h[0])continue;
        h[6]=a;h[7]=b;
        if(minimum(h,8,&stabilizer)!=pack(h,8))continue;
        REQUIRE(stabilizer>0 && 48%stabilizer==0 && sum+w[a]+w[b]==0);
        byte row[16];
        int32_t rate=0;
        uint16_t mul=1;
        for(int i=0,r=1;i<8;i++){
            if(i && h[i-1]==h[i])r++;else r=1;
            mul*=r;rate+=s[h[i]];
        }
        memcpy(row,h,8);memcpy(row+8,&rate,4);memcpy(row+12,&mul,2);
        row[14]=48/stabilizer;row[15]=0;
        REQUIRE(fwrite(row,16,1,eight)==1);
        totals[8]++;totals[11]+=row[14];
    }
    return 0;
}
API int build(const char*b6,const char*b8,U*output){
    memset(totals,0,sizeof(totals));
    six=fopen(b6,"wbx");eight=fopen(b8,"wbx");
    REQUIRE(six && eight);
    byte h[8];
    int rc=visit(h,0,0);
    REQUIRE(fclose(six)==0 && fclose(eight)==0);
    memcpy(output,totals,sizeof(totals));
    if(rc)return rc;
    REQUIRE(totals[8]==N);
    return 0;
}
