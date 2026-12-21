/* On the original eighth basis, add the new sixth trial to the live residual. */
#include "../density_oct/six.c"
static byte bins[16384][16],src[16384][24],result[16384][24];
API int plus6(const byte *x,const char *basis,const char *rhs,const char *dest,U *stat){
    int rc=setup6(x);
    if(rc)return rc;
    FILE *p=fopen(basis,"rb"),*g=fopen(rhs,"rb"),*r=fopen(dest,"wbx");
    REQUIRE(p&&g&&r);
    U count=0,peak=0;
    for(int k=0;k<N;k+=16384){
        int n=N-k<16384?N-k:16384;
        REQUIRE(fread(bins,16,n,p)==n && fread(src,24,n,g)==n);
        for(int j=0;j<n;j++){
            I y,z;U e,a;
            rc=triplets(bins[j],&z,&e,&count);
            if(rc)return rc;
            REQUIRE(e>=1 && e<((U)1<<30));
            e=1+((e-1)+3)/4;
            if(e>peak)peak=e;
            memcpy(&y,src[j],16);memcpy(&a,src[j]+16,8);
            REQUIRE(!__builtin_add_overflow(y,z,&z) && !__builtin_add_overflow(a,e,&e));
            memcpy(result[j],&z,16);memcpy(result[j]+16,&e,8);
        }
        REQUIRE(fwrite(result,24,n,r)==n);
    }
    REQUIRE(fgetc(p)==EOF&&feof(p)&&fclose(p)==0);
    REQUIRE(fgetc(g)==EOF&&feof(g)&&fclose(g)==0&&fclose(r)==0);
    free(idx6);idx6=NULL;
    stat[0]=count;stat[1]=peak;
    return 0;
}
