/* Damped stationary iteration on the complete eighth-rank array. */
#include "basis.c"
API int advance(const char*old,const char*res,const char*dest,int num,int den){
    FILE *f=old?fopen(old,"rb"):NULL,*g=fopen(res,"rb"),*o=fopen(dest,"wbx");
    REQUIRE((!old||f) && g && o && num>0 && num<=den && den<=1000);
    for(int i=0;i<N;i++){
        I x=0,z;U e;
        if(f)REQUIRE(fread(&x,16,1,f)==1);
        REQUIRE(fread(&z,16,1,g)==1 && fread(&e,8,1,g)==1);
        REQUIRE(x>-((I)1<<89) && x<((I)1<<89) && z>-((I)1<<99) && z<((I)1<<99));
        x+=z*num/den;
        REQUIRE(fwrite(&x,16,1,o)==1);
    }
    if(f)REQUIRE(fgetc(f)==EOF && feof(f) && fclose(f)==0);
    REQUIRE(fgetc(g)==EOF && feof(g) && fclose(g)==0 && fclose(o)==0);
    return 0;
}
API int combine(const char*b8,const char*candidate,const char*dest){
    FILE *f=fopen(b8,"rb"),*g=fopen(candidate,"rb"),*out=fopen(dest,"wbx");
    REQUIRE(f && g && out);
    for(int i=0;i<N;i++){
        byte h[16];I x;
        REQUIRE(fread(h,16,1,f)==1 && fread(&x,16,1,g)==1);
        REQUIRE(fwrite(h,8,1,out)==1 && fwrite(&x,16,1,out)==1);
    }
    REQUIRE(fgetc(f)==EOF && feof(f) && fclose(f)==0);
    REQUIRE(fgetc(g)==EOF && feof(g) && fclose(g)==0 && fclose(out)==0);
    return 0;
}
