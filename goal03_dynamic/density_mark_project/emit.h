/* Emit selected fresh powers onto complete fixed-marker orbits. */
typedef struct{U key;double v;} Row;
typedef struct{U key;double a[NODES],b[NODES],cost;} Input;
enum{NB=256,BUFFER=2048,CELL=1048576};
static Row buffer[NB][BUFFER],*hash;
static FILE*files[NB];
static int fill[NB],ng;
static double loss[3][2];
static U counts[3][2],posted;
static inline U scramble(U x){return x*11400714819323198485ULL;}
static inline U canon(const byte*h,int n){
    int low=123;
    U axes=0;
    for(int j=0;j<n;j++){
        int x=h[j];
        if(first[x]<low){low=first[x];axes=0;}
        if(first[x]==low)axes|=move[x];
    }
    axes&=((U)1<<ng)-1;U best=UINT64_MAX;
    while(axes){
        int r=__builtin_ctzll(axes);axes&=axes-1;
        byte a[8];
        for(int j=0;j<n;j++){
            int i=j,x=action[r][h[j]];
            while(i&&a[i-1]>x){a[i]=a[i-1];i--;}
            a[i]=x;
        }
        U k=pack(a,n);
        if(k<best)best=k;
    }
    return ((U)n<<56)|best;
}
static inline void post1(U key,double val){
    int j=scramble(key)>>56;
    buffer[j][fill[j]++]=(Row){key,val};
    posted++;
    if(fill[j]==BUFFER){
        if(fwrite(buffer[j],sizeof(Row),fill[j],files[j])!=fill[j])abort();
        fill[j]=0;
    }
}
static int emit(const Input*x,double*cut){
    int r=x->key&(1ULL<<60)?3:2;
    U id=x->key&~(1ULL<<60);
    int t=id>>56,m=t+r;
    REQUIRE(m>=6&&m<=8);
    if(x->cost<cut[(m-6)*2+r-2]){
        loss[m-6][r-2]+=x->cost;return 0;
    }
    counts[m-6][r-2]++;
    byte h[8];int p=OFFSET-w[root],K=0;
    for(int j=t-1;j>=0;j--){
        int a=id&127;id>>=7;
        h[j]=a;p-=w[a];K+=energy[a];
    }
    int first0=look[p];
    if(r==2){
        for(int k=0;k<np[p];k++){
            int a=pa[p][k],b=pb[p][k];
            int F=energy[a]+energy[b],e=K+F;
            double z=first0<0?0:(.09*(F-energy[first0])-.412)*eval_at(x->a,m,e);
            z+=eval_at(x->b,m,e);
            h[t]=a;h[t+1]=b;
            post1(canon(h,m),z*(2-(a==b)));
        }
    }else{
        REQUIRE(first0>=0);
        double v[28];for(int k=0;k<=27;k++)v[k]=-eval_at(x->a,m,K+k);
        for(int j=0;j<123;j++){
            int pp=p-w[j];
            h[t]=j;
            for(int k=0;k<np[pp];k++){
                int a=pa[pp][k],b=pb[pp][k];if(a<j)continue;
                int F=energy[j]+energy[a]+energy[b];
                h[t+1]=a;h[t+2]=b;
                post1(canon(h,m),v[F]/((1+(j==a))*(1+(j==b)+(a==b))));
            }
        }
    }
    return 0;
}
static int reduce1(int j,double*out,U*tally,U*seen){
    if(fill[j])REQUIRE(fwrite(buffer[j],sizeof(Row),fill[j],files[j])==fill[j]);
    REQUIRE(!fseek(files[j],0,SEEK_SET));int distinct=0;
    for(;;){
        int n=fread(buffer[j],sizeof(Row),BUFFER,files[j]);
        if(!n)break;
        *seen+=n;
        for(int k=0;k<n;k++){
            Row a=buffer[j][k];
            int u=(scramble(a.key)>>35)&(CELL-1);
            while(hash[u].key&&hash[u].key!=a.key)u=(u+1)&(CELL-1);
            if(!hash[u].key){
                hash[u].key=a.key;distinct++;REQUIRE(distinct<CELL*8/10);
            }
            hash[u].v+=a.v;
        }
    }
    REQUIRE(feof(files[j])&&!fclose(files[j]));
    for(int k=0;k<CELL;k++)if(hash[k].key){
        U tag=hash[k].key;
        int m=tag>>56,p=w[root],st;byte h[8];
        REQUIRE(m>=6&&m<=8);
        for(int i=m-1;i>=0;i--){h[i]=tag&127;tag>>=7;}
        REQUIRE(minimum(h,m,&st)==pack(h,m));
        double y=st/48.;
        for(int i=0,t=1;i<m;i++){
            int a=h[i];p+=w[a];
            t=i&&a==h[i-1]?t+1:1;
            y*=vv[a]*t;
        }
        REQUIRE(!p);
        out[m-6]+=y*hash[k].v*hash[k].v;
        tally[m-6]++;
        hash[k]=(Row){0,0.};
    }
    return 0;
}
API int complete(int num,const double*weights,const char*const*paths,const char*src,const char*small,double*cut,double*out,U*tally){
    ng=num;
    REQUIRE(num>0 && num<=8);
    REQUIRE(!preprocess(weights));
    posted=0;
    memset(counts,0,sizeof(counts));memset(loss,0,sizeof(loss));memset(fill,0,sizeof(fill));
    for(int i=0;i<NB;i++){files[i]=fopen(paths[i],"wb+x");REQUIRE(files[i]);}
    FILE*fp=fopen(src,"rb");REQUIRE(fp);
    Input a;
    while(fread(&a,sizeof(a),1,fp))REQUIRE(!emit(&a,cut));
    REQUIRE(feof(fp)&&!fclose(fp));
    fp=fopen(small,"rb");REQUIRE(fp);
    Row y;
    while(fread(&y,sizeof(y),1,fp))if((y.key>>56)==6)post1(y.key,y.v);
    REQUIRE(feof(fp)&&!fclose(fp));
    hash=calloc(CELL,sizeof(Row));REQUIRE(hash);U seen=0;
    for(int j=0;j<NB;j++){
        int code=reduce1(j,out,tally,&seen);if(code)return code;
    }
    REQUIRE(seen==posted);
    free(hash);memcpy(out+3,loss,sizeof(loss));memcpy(tally+3,counts,sizeof(counts));tally[9]=seen;
    return 0;
}
