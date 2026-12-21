/* Fifth order test, seventh-order defect. No six-to-eight transition. */
#include "../density_phase_current/graph.c"
static const int64_t *x,*add;
static const U *incoming;
static int pos7,used7,seen;
static unsigned __int128 total;
#define GRID ((I)1<<40)
static int price(byte*h){
    int st;
    U code=pack(h,7);
    if(code!=minimum(h,7,&st))return 0;
    seen++;code|=((U)7<<56);
    int orbit=48/st,rate=0,mul=1;
    for(int i=0,b=1;i<7;i++){
        b=(i&&h[i-1]==h[i])?b+1:1;
        rate+=s[h[i]];mul*=b;
    }
    I amp=0;int cnt=0;
    if(pos7<used7){
        REQUIRE(code<=incoming[pos7]);
        if(code==incoming[pos7]){amp=add[pos7]/orbit;cnt+=2;pos7++;}
    }
    for(int i=0;i<5;i++){
        if(i&&h[i]==h[i-1])continue;
        for(int j=i+1;j<6;j++){
            if(j>i+1&&h[j]==h[j-1])continue;
            for(int k=j+1;k<7;k++){
                if(k>j+1&&h[k]==h[k-1])continue;
                int a=look[OFFSET+w[h[i]]+w[h[j]]+w[h[k]]];if(a<0)continue;
                byte b[5];int idx=0,ct=1;
                for(int u=0;u<7;u++)if(u!=i&&u!=j&&u!=k){b[idx++]=h[u];ct+=h[u]==a;}
                b[idx]=a;
                int u=slot(words,minimum(b,5,&st)|((U)5<<56))->pos-1;
                REQUIRE(u>=0&&u<low);
                int den=h[i]==h[k]?6:(h[i]==h[j]||h[j]==h[k]?2:1);
                amp-=(I)x[u]*ct/(den*(int)orp[u]);
                cnt+=ct+1;
            }
        }
    }
    if(amp<0)amp=-amp;
    amp+=cnt;
    REQUIRE(amp<((I)1<<58));
    unsigned __int128 v=amp*amp;
    for(int j=0;j<7;j++)v=(v*500+s[h[j]]-1)/s[h[j]];
    REQUIRE(v<((I)1<<107));
    REQUIRE(!__builtin_mul_overflow(v,(U)(orbit*mul*500),&v));
    REQUIRE(!__builtin_add_overflow(v,(U)(rate-1),&v));
    v/=rate;
    REQUIRE(!__builtin_add_overflow(total,v,&total));
    return 0;
}
static int gen(byte*h,int k,int code){
    if(k==5){
        int p=OFFSET-code;
        for(int j=0;j<np[p];j++){
            if(pa[p][j]<h[k-1])continue;
            h[5]=pa[p][j];h[6]=pb[p][j];
            int r=price(h);if(r)return r;
        }
        return 0;
    }
    for(int i=k?h[k-1]:0;i<123;i++){
        if(k?first[i]<h[0]:first[i]!=i)continue;
        h[k]=i;int st;
        if(pack(h,k+1)==minimum(h,k+1,&st)){int r=gen(h,k+1,code+w[i]);if(r)return r;}
    }
    return 0;
}
API int evaluate(int n,U*keys,int64_t*p,int64_t*u,void*out){
    total=0;pos7=0;used7=n;incoming=keys;add=p;x=u;seen=0;
    byte H[8];int rc=gen(H,0,0);if(rc)return rc;
    REQUIRE(pos7==used7&&seen==2361188);
    memcpy(out,&total,16);return 0;
}
