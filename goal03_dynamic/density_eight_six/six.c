/* Dense perfect indexing for momentum-closed six-tuples and a reciprocal table. */
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
typedef unsigned char byte;
typedef __int128 I;
typedef unsigned __int128 U;
typedef uint64_t W;
enum{CAP=165966,RAW=7649598,NTRI=317750,M=65536};
static int code[123],shell[123],id[2*M+1];
static int comb2[123],comb3[123],offset[NTRI],labels[RAW];
static uint16_t leaf[NTRI];
static U weight[73][1100];
static byte maps[48][123],keys[CAP][6],pairs[28][8],triples[56][8];
typedef struct{I v[2]; W count[2];} Cell;
static Cell accum[CAP];
static int nr,filled;
static int tri(int a,int b,int c){
    return a+comb2[b]+comb3[c];
}
static int complete(int a,int b,int u){
    return u>=b?tri(a,b,u):(u<a?tri(u,a,b):tri(a,u,b));
}
static void sort6(byte *v){
    for(int i=1;i<6;i++){
        byte b=v[i];int j=i;
        while(j&&v[j-1]>b){v[j]=v[j-1];--j;}
        v[j]=b;
    }
}
static int insert6(byte *v,int target){
    CHECK(nr<CAP && target>=0 && target<RAW && !labels[target]);
    int n=nr++;
    for(int m=0;m<48;m++){
        byte z[6];
        for(int j=0;j<6;j++)z[j]=maps[m][v[j]];
        sort6(z);
        if(!m||memcmp(z,keys[n],6)<0)memcpy(keys[n],z,6);
        int t=offset[tri(z[0],z[1],z[2])]+leaf[tri(z[3],z[4],z[5])];
        CHECK(t>=0 && t<RAW);
        if(!labels[t]){labels[t]=n+1;filled++;}
        else CHECK(labels[t]==n+1);
    }
    CHECK(labels[target]==n+1);
    return n+1;
}
static int label6(int a,int b,int c,int d,int e,int u){
    int p=(u<=c)?offset[complete(a,b,u)]+leaf[tri(c,d,e)]:
                 offset[tri(a,b,c)]+leaf[complete(d,e,u)];
    if((unsigned)p>=RAW)return -1;
    int tag=labels[p];
    if(tag)return tag;
    byte v[6]={(byte)a,(byte)b,(byte)c,(byte)d,(byte)e,(byte)u};
    return insert6(v,p);
}
static U reciprocal(U a,U b){
    U M128=~(U)0;
    return (M128/b)*a+((M128%b)*a)/b;
}
static I high(I x,U b){
    U a=x<0?(U)(-x):(U)x;
    W i=(W)a,j=(W)(a>>64),k=(W)b,l=(W)(b>>64);
    U p=(U)i*l,q=(U)j*k;
    U mid=((U)i*k>>64)+(W)p+(W)q;
    I z=(I)((U)j*l+(p>>64)+(q>>64)+(mid>>64));
    return x<0?-z:z;
}
static int matrix(void){
    for(int z=0;z<=72;z++){
        U s=1487*8+4500*z;
        for(int i=0;i<10;i++)for(int j=0;j<10;j++){
            U f=1487+4500*i,g=1487+4500*j;
            weight[z][1000+10*i+j]=reciprocal((f+g)*250000,s*f*g);
            for(int k=0;k<10;k++){
                U t=1487+4500*k;
                weight[z][100*i+10*j+k]=reciprocal((f+g+t)*125000000,s*f*g*t);
            }
        }
    }
    return 0;
}
static int index6(void){
    static int bucket[2*M+1];
    for(int i=0;i<123;i++){
        comb2[i]=i*(i+1)/2;comb3[i]=i*(i+1)*(i+2)/6;
    }
    CHECK(tri(122,122,122)==NTRI-1);
    memset(bucket,0,sizeof(bucket));
    int x=0;
    for(int i=122;i>=0;i--){
        for(int j=i;j<123;j++)for(int k=j;k<123;k++){
            int t=M+code[i]+code[j]+code[k];
            CHECK(bucket[t]<65535);
            leaf[tri(i,j,k)]=bucket[t]++;
        }
        for(int j=0;j<=i;j++)for(int k=0;k<=j;k++){
            int t=M-code[i]-code[j]-code[k];
            offset[tri(k,j,i)]=x;
            x+=bucket[t];
        }
    }
    CHECK(x==RAW);
    return 0;
}
API int init6(const int32_t *m,const int32_t *q,const byte *act){
    CHECK(sizeof(I)==16);
    memset(labels,0,sizeof(labels));memset(accum,0,sizeof(accum));nr=filled=0;
    memcpy(maps,act,sizeof(maps));memcpy(code,m,sizeof(code));
    for(int i=0;i<=2*M;i++)id[i]=-1;
    for(int i=0;i<123;i++){
        CHECK(q[i]>=1487 && q[i]<=41987 && (q[i]-1487)%4500==0);
        CHECK(code[i]>=-13000 && code[i]<=13000 && id[M+code[i]]<0);
        shell[i]=(q[i]-1487)/4500;id[M+code[i]]=i;
        for(int k=0;k<48;k++)CHECK(maps[k][i]<123);
    }
    int a=0,b=0;
    for(int i=1;i<8;i++)for(int j=0;j<i;j++){
        byte *v=pairs[a++];v[0]=i;v[1]=j;
        for(int k=0,y=2;k<8;k++)if(k!=i && k!=j)v[y++]=k;
        for(int l=0;l<j;l++){
            byte *w=triples[b++];w[0]=i;w[1]=j;w[2]=l;
            for(int k=0,y=3;k<8;k++)if(k!=i && k!=j && k!=l)w[y++]=k;
        }
    }
    CHECK(a==28&&b==56);
    CHECK(!matrix()&&!index6());
    return 0;
}
static int one(const byte *h,I val){
    CHECK(val<((I)1<<89) && val>-((I)1<<89));
    I x=val*10000000000LL;
    int s=0,p=0;
    for(int i=0;i<8;i++){
        CHECK(h[i]<123&&(!i||h[i-1]<=h[i]));
        s+=shell[h[i]];p+=code[h[i]];
    }
    CHECK(p==0);
    U *table=weight[s];
    for(int t=0;t<28;t++){
        byte *v=pairs[t];
        int i=h[v[0]],j=h[v[1]];
        if(code[i]+code[j])continue;
        int n=label6(h[v[2]],h[v[3]],h[v[4]],h[v[5]],h[v[6]],h[v[7]]);
        CHECK(n>0);
        Cell *r=accum+n-1;
        I value=high(x,table[1000+10*shell[i]+shell[j]]);
        CHECK(!__builtin_add_overflow(r->v[0],value,&r->v[0]));
        r->count[0]++;
    }
    for(int t=0;t<56;t++){
        byte *v=triples[t];
        int i=h[v[0]],j=h[v[1]],k=h[v[2]];
        int u=id[M+code[i]+code[j]+code[k]];
        if(u<0)continue;
        int n=label6(h[v[3]],h[v[4]],h[v[5]],h[v[6]],h[v[7]],u);
        CHECK(n>0);
        Cell *r=accum+n-1;
        I value=-high(x,table[100*shell[i]+10*shell[j]+shell[k]]);
        CHECK(!__builtin_add_overflow(r->v[1],value,&r->v[1]));
        r->count[1]++;
    }
    return 0;
}
API int feed6(const byte *data,int n){
    CHECK(n>0 && n<=1000000);
    for(int i=0;i<n;i++){
        I x;
        memcpy(&x,data+24*i+8,16);
        int rc=one(data+24*i,x);
        if(rc)return rc;
    }
    return 0;
}
API int finish6(byte *out,int *used){
    for(int i=0;i<nr;i++){
        byte *dst=out+56*i;
        memcpy(dst,keys[i],6);memcpy(dst+8,accum[i].v,32);memcpy(dst+40,accum[i].count,16);
    }
    *used=filled;
    return nr;
}
