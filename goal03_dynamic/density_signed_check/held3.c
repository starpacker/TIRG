/* Independent cut-18, f=3. Enumerate labelled source positions, with integer costs. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define CHECK(x) do{if(!(x))return -__LINE__;}while(0)
typedef unsigned char byte;
typedef __int128 I;
enum{M=52000,D=317750,NF=7510};
typedef struct{
    byte F[3],x;
    uint32_t mate,stab,sigma;
    I z[28];
    uint32_t err[28];
} Row;
static int cluster[D],back[D],ids[NF][123],lookup[2*M+1];
static int ns,nc,shell[123],w[123],Q[123];
static byte T[48][123],inv[48][123];
static Row *rows;
static int rank3(int i,int j,int k){ return i+j*(j+1)/2+k*(k+1)*(k+2)/6; }
static void order(byte*v){
    if(v[0]>v[1]){int t=v[0];v[0]=v[1];v[1]=t;}
    if(v[1]>v[2]){int t=v[1];v[1]=v[2];v[2]=t;}
    if(v[0]>v[1]){int t=v[0];v[0]=v[1];v[1]=t;}
}
static int compatible(int a,int b,int c,int x){
    return lookup[M-w[a]-w[b]-w[c]-w[x]];
}
static int mapping(void){
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++){
        int t=rank3(a,b,c);
        if(cluster[t])continue;
        int fix[48],s=0,R=nc++;
        CHECK(R<NF);
        for(int j=0;j<48;j++){
            byte f[3]={T[j][a],T[j][b],T[j][c]};
            order(f);
            int y=rank3(f[0],f[1],f[2]);
            CHECK(!cluster[y]||cluster[y]==R+1);
            cluster[y]=R+1;back[y]=j;
            if(y==t)fix[s++]=j;
        }
        CHECK(s && !(48%s));
        for(int x=0;x<123;x++){
            if(ids[R][x]||compatible(a,b,c,x)<0)continue;
            int j=ns++,k=0;
            for(int r=0;r<s;r++){
                int y=T[fix[r]][x];
                CHECK(!ids[R][y]||ids[R][y]==j+1);
                ids[R][y]=j+1;
                k+=x==y;
            }
            CHECK(k && !(48%k));
        }
    }
    CHECK(nc==NF);
    rows=calloc(ns,sizeof(Row));
    CHECK(rows && sizeof(Row)==576);
    for(int a=0;a<123;a++)for(int b=a;b<123;b++)for(int c=b;c<123;c++){
        int t=rank3(a,b,c),r=cluster[t]-1;
        CHECK(r>=0 && r<NF);
        int j=back[t];
        byte h[3]={inv[j][a],inv[j][b],inv[j][c]};order(h);
        if(rank3(h[0],h[1],h[2])!=t)continue;
        int fix[48],s=0;
        for(int m=0;m<48;m++){
            byte g[3]={T[m][a],T[m][b],T[m][c]};
            order(g);if(rank3(g[0],g[1],g[2])==t)fix[s++]=m;
        }
        for(int x=0;x<123;x++){
            int p=ids[r][x]-1;
            if(p<0||rows[p].stab)continue;
            Row *out=rows+p;
            int y=compatible(a,b,c,x);
            CHECK(y>=0 && ids[r][y]);
            memcpy(out->F,h,3);out->x=x;out->mate=ids[r][y]-1;
            for(int m=0;m<s;m++)out->stab+=T[fix[m]][x]==x;
            out->sigma=a==c?6:1+(a==b || b==c);
            CHECK(out->stab && !(48%out->stab));
        }
    }
    for(int j=0;j<ns;j++)CHECK(rows[j].stab && rows[rows[j].mate].mate==j
                               && rows[rows[j].mate].stab==rows[j].stab);
    return 0;
}
API int held3(const char*source,const byte *maps,const int *mode,const int *rates,Row **out,uint64_t *stats){
    memcpy(T,maps,sizeof(T));memcpy(w,mode,sizeof(w));memcpy(Q,rates,sizeof(Q));
    for(int i=0;i<=2*M;i++)lookup[i]=-1;
    for(int i=0;i<123;i++){
        CHECK(w[i]>=-12288&&w[i]<=12288);
        lookup[M+w[i]]=i;shell[i]=(Q[i]-1487)/4500;
        for(int j=0;j<48;j++)inv[j][T[j][i]]=i;
    }
    int rc=mapping();if(rc)return rc;
    FILE *f=fopen(source,"rb");CHECK(f);
    uint64_t used=0,terms=0;
    byte v[32];
    while(fread(v,32,1,f)==1){
        if(v[15]>18)continue;
        I val;memcpy(&val,v+16,16);
        CHECK(val>-((I)1<<95)&&val<((I)1<<95));used++;
        for(int i=0;i<7;i++){
            byte A[6];
            for(int j=0,n=0;j<7;j++)if(i!=j)A[n++]=v[j];
            for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=b+1;c<6;c++){
                int t=rank3(A[a],A[b],A[c]),r=cluster[t]-1;
                int x=inv[back[t]][v[i]],p=ids[r][x]-1;
                if(p<0)continue;
                int l=0;int64_t d=1;
                for(int j=0;j<6;j++)if(j!=a && j!=b && j!=c){
                    l+=shell[A[j]];d*=Q[A[j]];
                }
                CHECK(l<=27 && d>0);
                I y=(val*125000000)/d;
                CHECK(!__builtin_add_overflow(rows[p].z[l],y,&rows[p].z[l]));
                rows[p].err[l]++;terms++;
            }
        }
    }
    CHECK(feof(f)&&fclose(f)==0);
    stats[0]=used;stats[1]=terms;
    *out=rows;return ns;
}
API void dropheld(void){free(rows);rows=NULL;}
