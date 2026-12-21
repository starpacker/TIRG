/* One pass to find every eighth-rank replacement over a fixed six-slot word.
   Each context has a header and at most 64 records, all 8 bytes. */
#include "basis.c"
typedef uint32_t D;
enum {NS=2361188,C=64606353,NC=819159814};
static U *key[2];
static D *tab[2];
static const int shift[2]={41,38};
static int index_at(int d,U x){
    int i=(x*11400714819323198485ULL)>>shift[d];
    int mask=(1u<<(64-shift[d]))-1;
    while(tab[d][i] && key[d][tab[d][i]-1]!=x)i=(i+1)&mask;
    return i;
}
static int scan(int d,const char*path){
    int m=d?N:NS;
    key[d]=malloc((size_t)m*8);
    tab[d]=calloc(1u<<(64-shift[d]),sizeof(D));
    FILE *f=fopen(path,"rb");
    REQUIRE(f && key[d] && tab[d]);
    byte row[40];
    for(int i=0;i<m;i++){
        REQUIRE(fread(row,d?16:40,1,f)==1);
        U x=pack(row,7+d);
        int p=index_at(d,x);
        REQUIRE(!tab[d][p]);
        tab[d][p]=i+1;
        key[d][i]=x;
    }
    REQUIRE(fgetc(f)==EOF && feof(f));
    fclose(f);
    return 0;
}
API int edges(const char*f6,const char*f7,const char*f8,const char*dest,U*report){
    int rc=scan(0,f7);
    if(rc)return rc;
    rc=scan(1,f8);
    if(rc)return rc;
    FILE *in=fopen(f6,"rb"),*out=fopen(dest,"wbx");
    REQUIRE(in && out);
    byte *buffer=malloc(1<<23);
    REQUIRE(buffer && !setvbuf(out,(char*)buffer,_IOFBF,1<<23));
    U pairs=0,sevens=0,weighted=0,weighted7=0,orbits=0;
    for(int i=0;i<C;i++){
        if(!(i%4000000)){fprintf(stderr,"octet contexts %d / %d\n",i,C);fflush(stderr);}
        byte h[8];U line[65];
        REQUIRE(fread(h,8,1,in)==1);
        int ob=h[6],p=OFFSET,rate=0,stab;
        REQUIRE(ob && !(48%ob));
        for(int j=0;j<6;j++){
            REQUIRE(h[j]<123);
            p-=w[h[j]];rate+=s[h[j]];
        }
        REQUIRE(h[7]==np[p] && np[p]>0);
        U hdr=np[p]+128*ob;
        int a=look[p];
        if(a>=0){
            h[6]=a;
            U y=minimum(h,7,&stab);
            U id=tab[0][index_at(0,y)];
            int mult=1;
            for(int j=0;j<6;j++)mult+=h[j]==a;
            REQUIRE(id && id<=NS && stab && !(48%stab));
            hdr|=id<<13|(U)mult<<35|(U)stab<<38|(U)a<<44;
            sevens++;weighted7+=(U)ob*mult;
        }
        line[0]=hdr;
        for(int j=0;j<np[p];j++){
            int u=pa[p][j],v=pb[p][j];
            h[6]=u;h[7]=v;
            U y=minimum(h,8,&stab);
            U id=tab[1][index_at(1,y)];
            REQUIRE(id && id<=N && stab && !(48%stab));
            int m=1,n=1;
            for(int t=0;t<6;t++){m+=h[t]==u;n+=h[t]==v;}
            int mult=u==v?m*(m+1)/2:m*n;
            int K=(rate+s[u]+s[v]-8*1487)/4500;
            REQUIRE(mult>0 && mult<=28 && K>=0 && K<=72);
            line[j+1]=(id-1)|((U)mult<<25)|((U)u<<30)|((U)v<<37)|((U)K<<44)|((U)stab<<51);
            pairs++;weighted+=(U)ob*mult;
            orbits+=(U)ob*mult*stab;
        }
        REQUIRE(fwrite(line,8,np[p]+1,out)==np[p]+1u);
    }
    REQUIRE(fgetc(in)==EOF && feof(in));
    REQUIRE(fclose(in)==0 && fclose(out)==0);
    free(buffer);
    for(int j=0;j<2;j++){free(key[j]);free(tab[j]);}
    report[0]=pairs;report[1]=sevens;report[2]=weighted;report[3]=weighted7;report[4]=orbits;
    REQUIRE(pairs==NC && weighted==28ULL*1487703124 && orbits==28ULL*48*N);
    return 0;
}
