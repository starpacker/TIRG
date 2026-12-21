/* Pure third-order birth. Keep full 63-bit word. Root is the stabilizer label. */
static int prepare9(const Cell**row,int n,double cutoff,double*cost,U*stats){
    int m,K,nz;double price;byte h[8];
    REQUIRE(!prep(row,n,h,&m,&price,&K,&nz));
    if(m!=7)return 0;
    for(int u=0;u<7;u++){
        int x=h[u],kept=K-energy[x];
        double cf[NODES],v[28];
        for(int j=0;j<NODES;j++)cf[j]=row[j][n].all-row[j][n].early[u];
        for(int j=0;j<=27;j++)v[j]=-eval_at(cf,9,kept+j);
        double norm=0;
        for(int j=0;j<size[3][x];j++){
            Lot a=kernels[3][x][j];
            norm+=a.w*v[a.add]*v[a.add];
        }
        norm*=price*qv[x]*504;
        cost[0]+=norm;
        if(norm<cutoff){cost[1]+=norm;stats[0]++;continue;}
        stats[1]++;
        byte t[9];int r=0;
        for(int l=0;l<7;l++)if(l!=u)t[r++]=h[l];
        int p=OFFSET+w[x];
        for(int j=0;j<123;j++){
            int pp=p-w[j];t[6]=j;
            for(int k=0;k<np[pp];k++){
                int a=pa[pp][k],b=pb[pp][k];if(a<j)continue;
                int F=energy[j]+energy[a]+energy[b];
                t[7]=a;t[8]=b;
                U key=canon(t,9);
                REQUIRE(key>0&&key<(1ULL<<63));
                post1(key,v[F]/((1+(j==a))*(1+(j==b)+(a==b))));
            }
        }
    }
    return 0;
}
static int reduce9(int j,double*out,U*tally,U*seen){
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
        U tag=hash[k].key;int p=w[root];byte h[9];
        for(int i=8;i>=0;i--){h[i]=tag&127;tag>>=7;}
        int st=0;
        for(int r=0;r<ng;r++){
            int good=1;
            for(int i=0;i<9&&good;i++){
                int x=action[r][h[i]];
                if(x<h[0]||x>h[8]){good=0;break;}
                int z=0;
                for(int j=0;j<9;j++)z+=(h[j]==x)-(h[j]==h[i]);
                good=(z==0);
            }
            st+=good;
        }
        REQUIRE(st>0&&ng%st==0);
        double y=st/(double)ng;
        for(int i=0,t=1;i<9;i++){
            int x=h[i];
            p+=w[x];t=i&&x==h[i-1]?t+1:1;
            y*=vv[x]*t;
        }
        REQUIRE(!p);
        out[2]+=y*hash[k].v*hash[k].v;
        tally[2]++;
        hash[k]=(Row){0,0.};
    }
    return 0;
}
API int rank9(int num,const double*weights,const char*const*paths,const char*const*src,double cutoff,double*out,U*tally){
    ng=num;
    REQUIRE(num>0&&num<=8);
    REQUIRE(!preprocess(weights));
    posted=0;
    memset(fill,0,sizeof(fill));
    for(int i=0;i<NB;i++){files[i]=fopen(paths[i],"wb+x");REQUIRE(files[i]);}
    Stream b;
    REQUIRE(!openstream(&b,src));
    int n;
    while((n=readstream(&b))>0)
        for(int j=0;j<n;j++)REQUIRE(!prepare9((const Cell**)b.row,j,cutoff,out,tally));
    REQUIRE(!n);
    hash=calloc(CELL,sizeof(Row));REQUIRE(hash);U seen=0;
    for(int j=0;j<NB;j++){
        int code=reduce9(j,out,tally,&seen);
        if(code)return code;
    }
    REQUIRE(seen==posted);
    free(hash);tally[3]=seen;
    return 0;
}
