/* Independent computation: multiset combinadic ranks and carry-free 32-bit convolution. */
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
typedef uint64_t W;
typedef unsigned __int128 U;
typedef __int128 I;
enum{N=31142228,D=12870};
typedef struct{W count,pad;U sums[7];} Entry;
static Entry bins[D];
static int C[17][9];
static byte oct[16384][16],val[16384][24];
API int sum8(const char*base,const char*input,const byte *shell,Entry*dest,W*peaks){
    ASSERT(sizeof(Entry)==128);
    FILE *f=fopen(base,"rb"),*g=fopen(input,"rb");
    ASSERT(f && g);
    memset(bins,0,sizeof(bins));
    for(int i=0;i<=16;i++){
        C[i][0]=1;
        for(int j=1;j<=8 && j<=i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    ASSERT(C[16][8]==D);
    W top=0,nz=0,imax=0,imin=0,irad=0;
    I hi=-((I)1<<123),lo=-hi;
    for(int s=0;s<N;s+=16384){
        int count=(N-s<16384)?N-s:16384;
        ASSERT(fread(oct,16,count,f)==count && fread(val,24,count,g)==count);
        for(int k=0;k<count;k++){
            byte *h=oct[k],a[8];
            int mult=1,run=1;
            for(int j=0;j<8;j++){
                ASSERT(h[j]<123);
                run=(j&&h[j]==h[j-1])?run+1:1;
                mult*=run;
                int z=shell[h[j]],b=j;
                ASSERT(z<9);
                while(b && a[b-1]>z){a[b]=a[b-1];b--;}
                a[b]=z;
            }
            int ix=0;
            for(int j=0;j<8;j++)ix+=C[a[j]+j][1+j];
            ASSERT(ix<D && h[14] && 48%h[14]==0);
            W fac=mult*48/h[14];
            Entry *B=bins+ix;
            I z;W e;
            memcpy(&z,val[k],16);memcpy(&e,val[k]+16,8);
            ASSERT(z>-((I)1<<99) && z<((I)1<<99));
            if(z>hi){imax=s+k;hi=z;}
            if(z<lo){imin=s+k;lo=z;}
            if(e>top){top=e;irad=s+k;}
            nz+=z!=0;
            U x=(U)(z<0?-z:z)+e;
            W d[4];for(int j=0;j<4;j++)d[j]=(uint32_t)(x>>(32*j));
            for(int j=0;j<4;j++){
                W m=fac*d[j];
                B->sums[j+j]+=(U)m*d[j];
                for(int l=0;l<j;l++)B->sums[l+j]+=2*(U)m*d[l];
            }
            ++B->count;
        }
    }
    ASSERT(fgetc(f)==EOF && feof(f) && fclose(f)==0);
    ASSERT(fgetc(g)==EOF && feof(g) && fclose(g)==0);
    memcpy(dest,bins,sizeof(bins));
    peaks[0]=top;peaks[1]=nz;peaks[2]=imin;peaks[3]=imax;peaks[4]=irad;
    return 0;
}
