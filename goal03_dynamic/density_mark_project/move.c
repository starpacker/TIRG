/* Terminal drift acting on a marked slot. Return simultaneous columns at t=0 and t=2. */
#include "../density_full_drift/norms.c"
typedef struct {U tag;double val;} Entry;
API int begin(int hi){
    dlo=hi==7?6:0;dhi=hi;count=as_control=0;
    dict=calloc(4194304,sizeof(Pair));REQUIRE(dict);
    memset(work,0,sizeof(work));
    k0=-.824-.824*.824*.824/6;k1=1.974-.824*.824/2;
    for(int i=0;i<123;i++){
        sq[i]=(s[i]-1487)/4500;r[i]=500./s[i];
        k0+=(.18*sq[i]-.412)*r[i];k1-=.5*r[i];
    }
    return 0;
}
API int newmark(int i,const Entry *row,int n){
    for(int j=0;j<n;j++){
        U v=row[j].tag;int m=v>>56;
        REQUIRE(m>=1 && m<=5);
        int K=s[i],p=w[i];
        byte h[6];
        for(int k=m-1;k>=0;k--){h[k]=v&127;v>>=7;K+=s[h[k]];p+=w[h[k]];}
        REQUIRE(!p&&count<3600000);
        h[m]=i;
        double a=2*s[i]*row[j].val/500.;
        if(m+1<=dhi && m+1>=dlo)emit(h,m+1,a,0.,1.);
        Field b={0};
        b.e[m]=row[j].val;
        b.z=500.*a/K;
        b.tag=pack(h,m+1)|((U)(m+1)<<56);
        REQUIRE(!transform(&b));
    }
    return count;
}
API int readlow(Pair*dest){
    int n=0;
    for(int i=0;i<4194304;i++)if(dict[i].tag&&(dict[i].tag>>56)<=6){
        REQUIRE(n<11593);dest[n]=dict[i];dest[n++].tag-=1ULL<<56;
    }
    free(dict);
    return n;
}
API int correct(const Pair*trial,int n){
    dlo=6;
    for(int j=0;j<n;j++){
        const Pair*v=trial+j;
        Field f={0};
        f.tag=v->tag;f.g=v->live;f.z=v->full-v->live;
        REQUIRE(!transform(&f));
    }
    return count;
}
API int merge(const char*src,double*out){
    FILE*f=fopen(src,"rb");REQUIRE(f);Pair y;
    int count0=0,seen=0;
    while(fread(&y,sizeof(y),1,f)){
        count0++;
        U tag=y.tag+(1ULL<<56);
        int i=(tag*11400714819323198485ULL)>>42;
        while(dict[i].tag && dict[i].tag!=tag)i=(i+1)&4194303;
        Pair*z=dict+i;
        seen+=(z->tag==tag);
        double pair[2];REQUIRE(!weight(&y,1,pair));
        int ord=y.tag>>56;REQUIRE(ord==6||ord==7);
        double*arr=out+(ord-6)*9;
        double v[3]={y.full+y.updated,z->live,z->full};
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)arr[3*a+b]+=pair[0]/pair[1]*v[a]*v[b];
    }
    REQUIRE(feof(f)&&!fclose(f)&&count0==165966+2361188);
    free(dict);
    return seen;
}
