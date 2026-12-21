/* Joint physical 7b -> 8 with a single exact integer division per incidence. */
#include "../density_oct/basis.c"
enum {N7=2361188,NC=64606353};
typedef struct{I x;int rate;} Term;
static byte src7[16384][24],dst7[16384][24];
API int plus7(const char *original,const char *prior,const char *trial,const char *edges,const char*src,const char*dest,U *stat){
    FILE *f=fopen(original,"rb"),*g=fopen(prior,"rb"),*h=fopen(trial,"rb");
    Term *T=malloc(N7*sizeof(*T));
    REQUIRE(f&&g&&h&&T);
    for(int j=0;j<N7;j++){
        byte a[40],b[40],v[40];
        REQUIRE(fread(a,40,1,f)==1&&fread(b,40,1,g)==1&&fread(v,40,1,h)==1);
        REQUIRE(!memcmp(a,b,7));
        memcpy(&T[j].x,v,16);
        REQUIRE(T[j].x>-((I)1<<89) && T[j].x<((I)1<<89));
        int rate=0;
        for(int k=0;k<7;k++){
            REQUIRE(a[k]<123);
            rate+=s[a[k]];
        }
        T[j].rate=rate;
    }
    REQUIRE(fgetc(f)==EOF&&feof(f)&&fclose(f)==0);
    REQUIRE(fgetc(g)==EOF&&feof(g)&&fclose(g)==0);
    REQUIRE(fgetc(h)==EOF&&feof(h)&&fclose(h)==0);
    I *sum=calloc(N,sizeof(I));
    uint16_t *rad=calloc(N,sizeof(uint16_t));
    FILE *in=fopen(edges,"rb");
    REQUIRE(in&&sum&&rad);
    U active=0,visited=0,width=0;
    for(int j=0;j<NC;j++){
        U head,line[64];
        REQUIRE(fread(&head,8,1,in)==1);
        int n=head&127;
        int a=(head>>13)&4194303;
        REQUIRE(n>0&&n<=62&&fread(line,8,n,in)==n);
        if(!a)continue;
        REQUIRE(a<=N7);
        int k=head>>44,ob=(head>>7)&63,m=(head>>35)&7,stab=(head>>38)&63;
        REQUIRE(k<123&&ob>0&&ob<=48&&m>0&&stab>0&&stab<=48);
        I x=T[a-1].x*(m*stab*ob);
        int d=48*T[a-1].rate;
        active++;visited+=n;
        for(int i=0;i<n;i++){
            U y=line[i];
            int u=(y>>30)&127,v=(y>>37)&127,l=y&33554431;
            REQUIRE(u<123 && v<123 && l<N);
            int diff=s[k]+1487-s[u]-s[v];
            REQUIRE(diff%9000==0);
            int dot=diff/9000;
            REQUIRE(dot>=-9 && dot<=9);
            I z=x*((1+(u!=v))*(-90*dot-206))/d;
            REQUIRE(!__builtin_add_overflow(sum[l],z,&sum[l]));
            REQUIRE(++rad[l]<=1344);
        }
    }
    REQUIRE(fgetc(in)==EOF&&feof(in)&&fclose(in)==0);
    free(T);
    FILE *r=fopen(src,"rb"),*out=fopen(dest,"wbx");
    REQUIRE(r&&out);
    for(int j=0;j<N;j+=16384){
        int n=(N-j<16384)?N-j:16384;
        REQUIRE(fread(src7,24,n,r)==n);
        for(int k=0;k<n;k++){
            I z;U e;
            memcpy(&z,src7[k],16);memcpy(&e,src7[k]+16,8);
            REQUIRE(!__builtin_add_overflow(z,sum[j+k],&z));
            REQUIRE(!__builtin_add_overflow(e,(U)rad[j+k],&e));
            memcpy(dst7[k],&z,16);memcpy(dst7[k]+16,&e,8);
            if(width<rad[j+k])width=rad[j+k];
        }
        REQUIRE(fwrite(dst7,24,n,out)==n);
    }
    REQUIRE(fgetc(r)==EOF&&feof(r)&&fclose(r)==0&&fclose(out)==0);
    free(sum);free(rad);
    stat[0]=active;stat[1]=visited;stat[2]=width;
    return 0;
}
