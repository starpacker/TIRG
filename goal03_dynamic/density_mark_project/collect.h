/* Aggregate the observed pre-derivative cell on F, then rank by unsymmetrized norm. */
static int emit0(Coupled*g,double*out,U*stats,FILE*dst){
    int r=g->key&(1ULL<<60)?3:2;
    U tag=g->key&~(1ULL<<60);
    int m=tag>>56,n=m+r;
    REQUIRE(n>=6&&n<=8);
    byte h[6];
    for(int j=m-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
    int st;
    REQUIRE(minimum(h,m,&st)==pack(h,m));
    int p=OFFSET-w[root],K=0;
    double v=st/48.;
    for(int j=0,k=0;j<m;j++){
        int x=h[j];
        k=j&&x==h[j-1]?k+1:1;
        p-=w[x];K+=energy[x];v*=k*vv[x];
    }
    for(int j=0;j<r;j++)v*=n-j;
    int x=look[p],cnt=0;
    double cost=0,original=0;
    if(r==2){
        REQUIRE(np[p]>0);
        if(x<0)for(int j=0;j<NODES;j++)REQUIRE(!g->a[j]);
        for(int j=0;j<np[p];j++){
            int a=pa[p][j],b=pb[p][j];
            int fresh=energy[a]+energy[b],e=K+fresh;
            double y=v*vv[a]*vv[b]*(2-(a==b));
            double aa=x<0?0:(.09*(fresh-energy[x])-.412)*eval_at(g->a,n,e);
            double bb=eval_at(g->b,n,e);
            cost+=y*(aa+bb)*(aa+bb);original+=y*aa*aa;
            cnt++;
        }
    }else{
        REQUIRE(x>=0);
        for(int j=0;j<size[3][x];j++){
            Lot a=kernels[3][x][j];
            double aa=eval_at(g->a,n,K+a.add);
            cost+=v*a.w*aa*aa;
        }
        cnt=2000;
    }
    int t=0;
    double threshold=1;
    while(t<24&&cost<threshold){t++;threshold*=.1;}
    int col=((n-6)*2+r-2)*25+t;
    stats[2*col]++;stats[2*col+1]+=cnt;out[2*col]+=cost;out[2*col+1]+=original;
    if(t<=16){
        REQUIRE(fwrite(g,sizeof(Coupled),1,dst)==1);
        REQUIRE(fwrite(&cost,sizeof(cost),1,dst)==1);
    }
    return 0;
}
static int reduce0(int l,double*out,U*stats,FILE*dst){
    REQUIRE(!writeblock(l) && !fseek(part[l],0,SEEK_SET));
    int active=0;
    U incoming=0;
    while(1){
        int m=fread(block[l],sizeof(Record),BUFF,part[l]);
        if(!m)break;
        incoming+=m;
        for(int j=0;j<m;j++){
            Record*r=block[l]+j;
            U key=r->key>>1;
            int i=(hashkey(key)>>32)&(LIMIT-1);
            while(set[i].key && set[i].key!=key)i=(i+1)&(LIMIT-1);
            if(!set[i].key){
                set[i].key=key;
                REQUIRE(++active<LIMIT*8/10);
            }
            double*a=(r->key&1)?set[i].b:set[i].a;
            for(int j0=0;j0<NODES;j0++)a[j0]+=r->coef[j0];
        }
    }
    REQUIRE(feof(part[l]) && incoming==events[l] && !fclose(part[l]));
    for(int i=0;i<LIMIT;i++)if(set[i].key){
        int code=emit0(set+i,out,stats,dst);
        if(code)return code;
        memset(set+i,0,sizeof(Coupled));
    }
    return 0;
}
API int build0(const char*const*paths,const double*weights,double*out,U*stats,const char*const*files,const char*save){
    REQUIRE(!preprocess(weights));
    memset(tail,0,sizeof(tail));memset(events,0,sizeof(events));
    for(int i=0;i<NPART;i++){part[i]=fopen(files[i],"w+bx");REQUIRE(part[i]);}
    Stream b;
    REQUIRE(!openstream(&b,paths));
    int n,total=0;
    while((n=readstream(&b))>0){
        for(int j=0;j<n;j++)REQUIRE(!collect((const Cell**)b.row,j));
        total+=n;
    }
    REQUIRE(!n);
    set=calloc(LIMIT,sizeof(Coupled));REQUIRE(set);
    FILE*dst=fopen(save,"wbx");REQUIRE(dst);
    for(int i=0;i<NPART;i++){
        int code=reduce0(i,out,stats,dst);
        if(code)return code;
    }
    REQUIRE(!fclose(dst));
    free(set);
    return total;
}
