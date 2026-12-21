/* Transfer any complete eighth-order correction to rank seven. */
#include "basis.c"
enum {M7=2361188,NC6=64606353};
static U key7[M7];
static uint32_t table7[1<<23];
static I result[M7];
static U width[M7],hits[M7];
static inline int slot7(U y){
    int k=(y*11400714819323198485ULL)>>41;
    while(table7[k] && key7[table7[k]-1]!=y)k=(k+1)&8388607;
    return k;
}
static inline I absint(I x){return x<0?-x:x;}
API int drop7(const char*test,const char*e8,const char*p7,const char*p8,const char*dest,int64_t bias,U*report){
    FILE *x=fopen(test,"rb"),*b=fopen(p8,"rb"),*o=fopen(p7,"rb"),*f=fopen(e8,"rb");
    I *v=malloc((size_t)N*16);
    REQUIRE(x && b && o && f && v && llabs(bias)<2000000000000000LL);
    REQUIRE(fread(v,16,N,x)==N && fgetc(x)==EOF && feof(x) && fclose(x)==0);
    memset(table7,0,sizeof(table7));memset(result,0,sizeof(result));
    memset(width,0,sizeof(width));memset(hits,0,sizeof(hits));
    for(int i=0;i<M7;i++){
        byte h[40];
        REQUIRE(fread(h,40,1,o)==1);
        key7[i]=pack(h,7);
        int k=slot7(key7[i]);
        REQUIRE(!table7[k]);table7[k]=1+i;
    }
    REQUIRE(fgetc(o)==EOF && feof(o) && fclose(o)==0);
    U uniform=0,bias_hits=0;
    for(int i=0;i<N;i++){
        byte t[16];int32_t q;
        REQUIRE(fread(t,16,1,b)==1);
        memcpy(&q,t+8,4);
        REQUIRE(q>0 && absint(v[i])<((I)1<<89));
        v[i]=500*v[i]/q;
        int m=0;
        for(int j=0;j<8;j++)m+=t[j]==61;
        if(!m)continue;
        uniform++;bias_hits+=m;
        int skip=0;U key=0;
        for(int j=0;j<8;j++){
            if(!skip && t[j]==61){skip=1;continue;}
            key=(key<<7)|t[j];
        }
        int r=(int)table7[slot7(key)]-1;
        REQUIRE(r>=0 && !hits[r]);
        const I scale=1000000000000000000LL;
        I z=v[i];
        result[r]=48*m*((z/scale)*bias+(z%scale)*bias/scale);
        width[r]=48*m*(3+absint(z)/scale);
        hits[r]=m;
    }
    REQUIRE(uniform==M7 && fgetc(b)==EOF && feof(b) && fclose(b)==0);
    U links=0,headers=0;
    for(int k=0;k<NC6;k++){
        U header,row[64];
        REQUIRE(fread(&header,8,1,f)==1);
        int a=(header>>13)&4194303,n=header&127,ob=(header>>7)&63;
        REQUIRE(n>0 && n<=64 && fread(row,8,n,f)==(size_t)n);
        if(!a)continue;
        REQUIRE(a<=M7);headers++;
        int id=a-1,u=header>>44;
        I z=0;U err=0;
        for(int j=0;j<n;j++){
            U t=row[j];
            int src=t&33554431,i=(t>>30)&127,l=(t>>37)&127;
            int64_t p=s[i],q=s[l];
            int64_t di=(s[u]+p-q-1487)/9000,dj=(s[u]+q-p-1487)/9000;
            int64_t top=2*((90*dj-206)*p+(90*di-206)*q);
            REQUIRE(llabs(top)<2*p*q);
            int w=((t>>25)&31)*(t>>51);
            z+=w*(v[src]*top/(p*q));
            err+=3*w;
        }
        links+=n;
        REQUIRE(!__builtin_add_overflow(result[id],z*ob,&result[id]));
        width[id]+=err*ob;
        hits[id]+=n;
    }
    REQUIRE(fgetc(f)==EOF && feof(f) && fclose(f)==0);
    free(v);
    FILE *out=fopen(dest,"wbx");REQUIRE(out);
    for(int i=0;i<M7;i++){
        byte row[40]={0};U y=key7[i];
        for(int l=6;l>=0;l--){row[l]=y&127;y>>=7;}
        I z=result[i]/48;U e=(width[i]+47)/48+1;
        memcpy(row+8,&z,16);memcpy(row+24,&e,8);memcpy(row+32,&hits[i],8);
        REQUIRE(fwrite(row,40,1,out)==1);
    }
    REQUIRE(fclose(out)==0);
    report[0]=uniform;report[1]=bias_hits;report[2]=headers;report[3]=links;
    return 0;
}
