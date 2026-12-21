/* Transpose action of the uncontracted cubic force on the six-slot source. */
#include "basis.c"
#define MASK6 ((1u<<24)-1)
#define KEYS6 ((1ULL<<42)-1)
#define NUM6 165966
static U *idx6;
static I vals[NUM6];
static int stab6[NUM6];
static inline int slot(U v){
    int a=(v*11400714819323198485ULL)>>40;
    while(idx6[a] && (idx6[a]&KEYS6)!=v)a=(a+1)&MASK6;
    return a;
}
static inline U ordered(const byte h[6]){
    byte y[6];
    for(int i=0;i<6;i++){
        int j=i;
        while(j>0 && y[j-1]>h[i]){y[j]=y[j-1];j--;}
        y[j]=h[i];
    }
    return pack(y,6);
}
static int setup6(const byte*rows){
    idx6=calloc(1+MASK6,sizeof(U));REQUIRE(idx6);
    int done=0;
    for(int i=0;i<NUM6;i++){
        const byte*h=rows+i*24;
        I x;memcpy(&x,h+8,16);
        REQUIRE(x>-((I)1<<89) && x<((I)1<<89));
        for(int j=0;j<6;j++)REQUIRE(h[j]<123);
        int stab;
        REQUIRE(minimum(h,6,&stab)==pack(h,6) && stab>0 && !(48%stab));
        vals[i]=x;stab6[i]=stab;
        for(int g=0;g<48;g++){
            byte t[6];
            for(int j=0;j<6;j++)t[j]=action[g][h[j]];
            U v=ordered(t);
            int a=slot(v);U word=v+(((U)i+1)<<42);
            REQUIRE(!idx6[a]||idx6[a]==word);
            done+=!idx6[a];idx6[a]=word;
        }
    }
    REQUIRE(done==7649598);
    return 0;
}
static inline int triplets(const byte *h, I *mid, U*err, U*count){
    I z=0;U e=0;
    for(int a=0;a<6;a++){
        if(a && h[a-1]==h[a])continue;
        for(int b=a+1;b<7;b++){
            if(b!=a+1 && h[b-1]==h[b])continue;
            for(int c=b+1;c<8;c++){
                if(c!=b+1 && h[c-1]==h[c])continue;
                int i=look[OFFSET+w[h[a]]+w[h[b]]+w[h[c]]];
                if(i<0)continue;
                U key=0;
                int m=1,left=1;
                for(int j=0;j<8;j++){
                    if(j==a||j==b||j==c)continue;
                    if(left && i<h[j]){key=(key<<7)|i;left=0;}
                    key=(key<<7)|h[j];
                    m+=i==h[j];
                }
                if(left)key=(key<<7)|i;
                int id=(int)(idx6[slot(key)]>>42)-1;
                REQUIRE(id>=0 && id<NUM6);
                int perm=h[a]==h[c]?1:(h[a]==h[b]||h[b]==h[c]?3:6);
                int f=stab6[id]*perm*m;
                z-=vals[id]*f;e+=4*f;(*count)++;
            }
        }
    }
    *mid=z*h[14]/288;
    *err=1+(e*h[14]+287)/288;
    return 0;
}
API int lift(const byte*rows,const char*file,const char*dest,U*report){
    int rc=setup6(rows);
    if(rc)return rc;
    FILE *in=fopen(file,"rb"),*out=fopen(dest,"wbx");
    REQUIRE(in && out);
    U count=0,mx=0,nz=0;
    for(int j=0;j<N;j++){
        if(!(j%4000000)){fprintf(stderr,"six to eight %d / %d\n",j,N);fflush(stderr);}
        byte h[16];I z;U e;
        REQUIRE(fread(h,16,1,in)==1);
        rc=triplets(h,&z,&e,&count);
        if(rc)return rc;
        nz+=(z!=0);
        if(e>mx)mx=e;
        REQUIRE(fwrite(&z,16,1,out)==1 && fwrite(&e,8,1,out)==1);
    }
    REQUIRE(fgetc(in)==EOF && feof(in) && fclose(in)==0 && fclose(out)==0);
    free(idx6);
    report[0]=count;report[1]=mx;report[2]=nz;
    return 0;
}
