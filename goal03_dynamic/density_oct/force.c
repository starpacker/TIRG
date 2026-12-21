/* Full eighth-rank source and arbitrary-candidate residual.
   Each six-slot context emits all compatible pairs simultaneously. */
#include "basis.c"
enum {N7=2361188, NS7=133944, NS8=1840026, NC6=64606353};
static I *out8,*val,*old7;
static U *er8;
static uint32_t *ids;
static inline I mag(I x){return x<0?-x:x;}
static int parents(const char*file,const byte*raw,int n,int count,int limit){
    uint32_t *table=calloc(1<<23,sizeof(uint32_t));
    REQUIRE(table);
    for(int j=0;j<count;j++){
        const byte*h=raw+24*j;
        U key=pack(h,n);int k=(key*11400714819323198485ULL)>>41;
        while(table[k]){
            REQUIRE(memcmp(h,raw+24*(table[k]-1),n));
            k=(k+1)&8388607;
        }
        table[k]=1+j;
    }
    FILE*f=fopen(file,"rb");REQUIRE(f);
    int found=0;
    for(int j=0;j<limit;j++){
        byte h[40];
        REQUIRE(fread(h,n==7?40:16,1,f)==1);
        U key=pack(h,n);int k=(key*11400714819323198485ULL)>>41;
        while(table[k] && memcmp(h,raw+24*(table[k]-1),n))k=(k+1)&8388607;
        if(table[k]){
            I x;memcpy(&x,raw+24*(table[k]-1)+8,16);
            REQUIRE(mag(x)<((I)1<<89));
            if(n==7)old7[j]+=x;
            else {val[table[k]]=x;ids[j]=table[k];}
            found++;
        }
    }
    REQUIRE(found==count && fgetc(f)==EOF && feof(f) && fclose(f)==0);
    free(table);
    return 0;
}
static int apply(const char*edges,int trial){
    FILE *in=fopen(edges,"rb");REQUIRE(in);
    byte *buf=malloc(1<<23);
    REQUIRE(buf && !setvbuf(in,(char*)buf,_IOFBF,1<<23));
    for(int i=0;i<NC6;i++){
        if(!(i%10000000)){fprintf(stderr,"pair action %d / %d\n",i,NC6);fflush(stderr);}
        U head,line[64];
        REQUIRE(fread(&head,8,1,in)==1);
        int n=head&127, ob=(head>>7)&63;
        REQUIRE(n>0 && n<=64 && ob>0 && ob<=48);
        REQUIRE(fread(line,8,n,in)==(size_t)n);
        I group=0;U err=0;
        for(int j=0;j<n;j++){
            U t=line[j];
            int id=t&33554431;
            REQUIRE(id<N);
            uint32_t pos=trial?(uint32_t)id:ids[id];
            if(!trial && !pos)continue;
            I x=val[pos];
            int m=(t>>25)&31, u=(t>>30)&127, v=(t>>37)&127;
            int stab=t>>51;
            int64_t a=s[u],b=s[v],rate=8*1487+4500*((t>>44)&127);
            I y=trial?(x*(125000*(a+b))/(a*b*rate)):(x*(250*(a+b))/(a*b));
            group-=y*(m*stab);
            err+=(trial?1:2)*m*stab;
        }
        int q7=(head>>13)&4194303;
        if(trial)q7=0;
        I term=0;U e7=0;
        if(q7){
            int m=(head>>35)&7,stab=(head>>38)&63;
            REQUIRE(q7<=N7 && m && stab && stab<=48);
            term=old7[q7-1]*(m*stab);
            e7=13*m*stab;
        }
        for(int j=0;j<n;j++){
            U t=line[j];
            int id=t&33554431;
            int u=(t>>30)&127, v=(t>>37)&127;
            int f=ob*(1+(u!=v));
            I z=group;
            if(q7){
                int k=head>>44;
                int dot=(s[k]+1487-s[u]-s[v])/9000;
                z+=term*(-90*dot-206)/500;
            }
            REQUIRE(mag(z)<((I)1<<106));
            REQUIRE(!__builtin_add_overflow(out8[id],z*f,&out8[id]));
            er8[id]+=(err+e7)*f;
        }
    }
    REQUIRE(fgetc(in)==EOF && feof(in) && fclose(in)==0);
    free(buf);
    return 0;
}
static int finish(const char*src,const char*dest,int64_t lin,int trial,const char*b8){
    const I scale=1000000000000000000LL;
    FILE *in=fopen(src,"rb"),*out=fopen(dest,"wbx"),*basis=trial?fopen(b8,"rb"):NULL;
    REQUIRE(in && out && (!trial||basis) && llabs(lin)<100000000000000LL);
    for(int i=0;i<N;i++){
        I g,x;U b;
        REQUIRE(fread(&g,16,1,in)==1 && fread(&b,8,1,in)==1);
        REQUIRE(mag(g)<((I)1<<105) && b<(1ULL<<48));
        U e=b+(er8[i]+47)/48+1;
        if(trial){
            byte h[16];int32_t rate;
            REQUIRE(fread(h,16,1,basis)==1);
            memcpy(&rate,h+8,4);
            x=val[i]*4000/rate;
            e+=3+mag(x)/scale;
            g-=val[i];
        }else{
            x=8*val[ids[i]];
            e+=2+8*(1+mag(x/8)/scale);
        }
        I v=(x/scale)*lin+(x%scale)*lin/scale;
        I z=g+v+out8[i]/48;
        REQUIRE(fwrite(&z,16,1,out)==1 && fwrite(&e,8,1,out)==1);
    }
    if(trial)REQUIRE(fclose(basis)==0);
    REQUIRE(fgetc(in)==EOF && feof(in) && fclose(in)==0 && fclose(out)==0);
    return 0;
}
static int init8(int trial){
    out8=calloc(N,sizeof(I));er8=calloc(N,8);
    val=calloc(trial?N:(NS8+1),sizeof(I));
    REQUIRE(out8 && er8 && val);
    return 0;
}
static void free8(void){
    free(val);free(out8);free(er8);free(old7);free(ids);
    val=out8=old7=NULL;ids=NULL;er8=NULL;
}
API int forcing(const char*p7,const char*p8,const char*edges,const char*src,const char*dest,
                const byte*z7,const byte*z8,const byte*test7,int64_t lin){
    int r=init8(0);if(r)return r;
    old7=malloc(N7*sizeof(I));
    ids=calloc(N,sizeof(uint32_t));
    REQUIRE(old7 && ids);
    memcpy(old7,test7,16*N7);
    for(int i=0;i<N7;i++)REQUIRE(mag(old7[i])<((I)1<<89));
    r=parents(p7,z7,7,NS7,N7);if(r)return r;
    r=parents(p8,z8,8,NS8,N);if(r)return r;
    r=apply(edges,0);if(r)return r;
    r=finish(src,dest,lin,0,NULL);
    free8();
    return r;
}
API int residual(const char*p8,const char*edges,const char*src,const char*dest,const char*test,int64_t lin){
    int r=init8(1);if(r)return r;
    FILE *f=fopen(test,"rb");REQUIRE(f);
    REQUIRE(fread(val,sizeof(I),N,f)==N && fgetc(f)==EOF && feof(f) && fclose(f)==0);
    for(int i=0;i<N;i++)REQUIRE(mag(val[i])<((I)1<<89));
    r=apply(edges,1);if(r)return r;
    r=finish(src,dest,lin,1,p8);
    free8();
    return r;
}
