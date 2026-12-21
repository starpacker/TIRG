/* Shard by canonical spectator word only; no two shards interact. */
#include "gram.c"
API int streamed(const byte*a,int m,const byte*b,int n,int f,int ns,
                 const char*const*names,double *res,U*report){
    REQUIRE(f>=3 && f<=7 && ns>0 && ns<=256 && !(ns&(ns-1)));
    prepare();REQUIRE(!kernels());
    buckets=ns;
    for(int j=0;j<ns;j++){
        Segment*q=part+j;
        q->f=fopen(names[j],"w+bx");q->data=malloc(8192*sizeof(Item));
        q->pos=q->length=0;
        REQUIRE(q->f && q->data);
    }
    limit=10000000000ULL;used=0;
    REQUIRE((f==7||!collect(a,m,7,f)) && (f==3||!collect(b,n,8,f)));
    fprintf(stderr,"F=%d records %llu\n",f,(unsigned long long)used);fflush(stderr);
    size_t total=used;
    for(int j=0;j<ns;j++){
        Segment*q=part+j;
        REQUIRE(!flush_segment(q) && !fseek(q->f,0,SEEK_SET));
        free(q->data);q->data=NULL;
    }
    for(int j=0;j<ns;j++){
        Segment*q=part+j;
        used=q->length;
        REQUIRE(used<35000000 && used<=total);
        total-=used;
        if(!used){REQUIRE(!fclose(q->f));continue;}
        list=malloc(used*sizeof(Item));
        REQUIRE(list && fread(list,sizeof(Item),used,q->f)==used && !fclose(q->f));
        REQUIRE(!radix());
        memset(sums,0,sizeof(sums));memset(pos,0,sizeof(pos));memset(ops,0,sizeof(ops));
        U nf=0;
        for(size_t i=0;i<used;){
            size_t j1=i+1;U k=list[i].tag>>13;
            REQUIRE((((k*11400714819323198485ULL)>>56)&(ns-1))==(U)j);
            while(j1<used && (list[j1].tag>>13)==k)j1++;
            REQUIRE(!group(i,j1,f));
            i=j1;nf++;
        }
        free(list);list=NULL;
        memcpy(res+32*j,sums,sizeof(sums));memcpy(res+32*j+16,pos,sizeof(pos));
        memcpy(report+18*j,ops,sizeof(ops));
        report[18*j+16]=nf;report[18*j+17]=used;
    }
    buckets=0;
    REQUIRE(!total);
    return 0;
}
