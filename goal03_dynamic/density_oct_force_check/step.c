/* Verify every update via the signed integer quotient and remainder. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define ASSERT(x) do{if(!(x))return -__LINE__;}while(0)
typedef unsigned char byte;
typedef __int128 I;
enum{N=31142228,B=8192};
static byte r[B][24],old[B][16],v[B][16],src[B][16],joined[B][24];
API int verify(const char *before,const char *res,const char *after,const char*base,const char*paired){
    FILE *f=before?fopen(before,"rb"):NULL,*g=fopen(res,"rb"),*h=fopen(after,"rb");
    FILE *p=paired?fopen(base,"rb"):NULL,*q=paired?fopen(paired,"rb"):NULL;
    ASSERT((!before||f)&&g&&h&&(!paired||(p&&q)));
    for(int start=0;start<N;start+=B){
        int n=(N-start<B)?N-start:B;
        ASSERT(fread(r,24,n,g)==n&&fread(v,16,n,h)==n);
        if(f)ASSERT(fread(old,16,n,f)==n);
        if(q)ASSERT(fread(src,16,n,p)==n&&fread(joined,24,n,q)==n);
        for(int i=0;i<n;i++){
            I x=0,z,y;
            memcpy(&z,r[i],16);memcpy(&y,v[i],16);
            if(f)memcpy(&x,old[i],16);
            ASSERT(z>-((I)1<<99)&&z<((I)1<<99));
            ASSERT(x>-((I)1<<89)&&x<((I)1<<89));
            ASSERT(y>-((I)1<<89)&&y<((I)1<<89));
            if(f){
                I w=z*383-(y-x)*500;
                ASSERT((z>=0&&w>=0&&w<500)||(z<0&&w<=0&&w>-500));
            }else ASSERT(y==z);
            if(q)ASSERT(!memcmp(src[i],joined[i],8)&&!memcmp(v[i],joined[i]+8,16));
        }
    }
    ASSERT(fgetc(g)==EOF&&feof(g)&&fclose(g)==0);
    ASSERT(fgetc(h)==EOF&&feof(h)&&fclose(h)==0);
    if(f)ASSERT(fgetc(f)==EOF&&feof(f)&&fclose(f)==0);
    if(q){
        ASSERT(fgetc(p)==EOF&&feof(p)&&fclose(p)==0);
        ASSERT(fgetc(q)==EOF&&feof(q)&&fclose(q)==0);
    }
    return N;
}
