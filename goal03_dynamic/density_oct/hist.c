/* Integer norm with 256-bit accumulation by the nine shell counts. */
#include "basis.c"
typedef unsigned __int128 W;
typedef struct {U tag,cnt,words[4];} Bin;
static Bin table[65536];
static inline int square(Bin*b,W x,U factor){
    REQUIRE(x<((W)1<<100) && factor<=40320*48);
    W a=(U)x,c=x>>64;
    W u=a*a;
    W v=(u>>64)+2*a*c;
    W t=(v>>64)+c*c;
    U d[4]={(U)u,(U)v,(U)t,t>>64};
    W carry=0;
    for(int k=0;k<4;k++){
        carry+=(W)factor*d[k]+b->words[k];
        b->words[k]=carry;
        carry>>=64;
    }
    REQUIRE(!carry);
    b->cnt++;
    return 0;
}
API int price(const char*b8,const char*f0,Bin*answer,U*maxima){
    FILE*f=fopen(f0,"rb"),*g=fopen(b8,"rb");
    REQUIRE(f && g && sizeof(Bin)==48);
    memset(table,0,sizeof(table));
    U maxrad=0,nonzero=0;
    for(int r=0;r<N;r++){
        byte h[16];I z;U e;
        REQUIRE(fread(h,16,1,g)==1 && fread(&z,16,1,f)==1 && fread(&e,8,1,f)==1);
        U tag=0;int rate=0,tot=0;
        for(int j=0;j<8;j++){
            int a=h[j];REQUIRE(a<123);
            tot+=w[a];rate+=s[a];
            tag+=(U)1<<(4*((s[a]-1487)/4500));
        }
        int32_t check;uint16_t mul;
        memcpy(&check,h+8,4);memcpy(&mul,h+12,2);
        REQUIRE(rate==check && !tot && h[14] && 48%h[14]==0);
        int p=(tag*11400714819323198485ULL)>>48;
        while(table[p].tag && table[p].tag!=tag)p=(p+1)&65535;
        table[p].tag=tag;
        REQUIRE(z>-((I)1<<99) && z<((I)1<<99));
        W x=(z<0?-z:z)+e;
        REQUIRE(square(&table[p],x,mul*(48/h[14]))==0);
        if(maxrad<e)maxrad=e;
        nonzero+=(z!=0);
    }
    REQUIRE(fgetc(f)==EOF && feof(f) && fclose(f)==0);
    REQUIRE(fgetc(g)==EOF && feof(g) && fclose(g)==0);
    int n=0;
    for(int j=0;j<65536;j++)if(table[j].tag)answer[n++]=table[j];
    maxima[0]=maxrad;maxima[1]=nonzero;
    return n;
}
