/* Make a sparse proxy without ever discarding support in the certificate.
   The floating selector merely decides which terms will be evaluated together. */
#include "../density_oct/force.c"
#include <math.h>
API int selection(const byte*src8,const char*b8,const char*in,const char*dst,U *counts){
    ids=calloc(N,4);val=calloc(NS8+1,16);
    REQUIRE(ids && val);
    int rc=parents(b8,src8,8,NS8,N);
    if(rc)return rc;
    FILE *f=fopen(b8,"rb"),*g=fopen(in,"rb"),*o=fopen(dst,"wbx");
    REQUIRE(f && g && o);
    for(int i=0;i<N;i++){
        byte row[16];I v;
        REQUIRE(fread(row,16,1,f)==1 && fread(&v,16,1,g)==1);
        int rate;uint16_t mult;
        memcpy(&rate,row+8,4);memcpy(&mult,row+12,2);
        REQUIRE(mag(v)<((I)1<<89) && rate>0);
        I z=val[ids[i]]+500*v/rate;
        double a=(double)z*1e-18;
        double w=a*a*mult*rate/(500.*row[14]);
        for(int r=0;r<8;r++)w*=500./s[row[r]];
        int j=0;
        double t=1.e-1;
        while(j<48 && w<t){t*=.5;j++;}
        counts[j]++;
        row[15]=j;
        REQUIRE(fwrite(row,16,1,o)==1 && fwrite(&z,16,1,o)==1);
    }
    free(ids);free(val);
    REQUIRE(fgetc(f)==EOF && feof(f) && fclose(f)==0 && fgetc(g)==EOF && feof(g) && fclose(g)==0 && fclose(o)==0);
    return 0;
}
