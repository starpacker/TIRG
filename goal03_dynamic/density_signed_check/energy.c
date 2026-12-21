/* Integer energy histograms for the physical, pre-divided sources. */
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
enum{D=12870,B=8192};
typedef struct{W count,mass;U sums[7];} Entry;
static Entry bins[49*D];
static int C[17][9];
static byte src[B][32];
API int energy(const char*input,int h,const byte*shell,void **dest){
    ASSERT((h==7||h==8)&&sizeof(Entry)==128);
    FILE *f=fopen(input,"rb");
    ASSERT(f);
    memset(bins,0,sizeof(bins));
    for(int i=0;i<=16;i++){
        C[i][0]=1;
        for(int j=1;j<=8 && j<=i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    int N=h==7?2361188:31142228;
    for(int k=0;k<N;k+=B){
        int n=N-k<B?N-k:B;
        ASSERT(fread(src,32,n,f)==n);
        for(int t=0;t<n;t++){
            byte *v=src[t],a[8];
            int mult=1,run=1,level=v[15],rate=0;
            ASSERT(level<=48 && v[14] && 48%v[14]==0);
            for(int j=0;j<h;j++){
                ASSERT(v[j]<123 && (!j || v[j-1]<=v[j]));
                run=j&&v[j]==v[j-1]?run+1:1;
                mult*=run;
                int z=shell[v[j]],i=j;
                ASSERT(z<9);
                rate+=1487+4500*(z+(z>=7));
                while(i && a[i-1]>z){a[i]=a[i-1];i--;}
                a[i]=z;
            }
            int q;uint16_t w;
            memcpy(&q,v+8,4);memcpy(&w,v+12,2);
            ASSERT(q==rate && w==mult);
            int ix=0;
            for(int j=0;j<h;j++)ix+=C[a[j]+j][1+j];
            ASSERT(ix<D);
            W fac=mult*(48/v[14]);
            Entry *r=bins+level*D+ix;
            I z;
            memcpy(&z,v+16,16);
            ASSERT(z>-((I)1<<95)&&z<((I)1<<95));
            U x=z<0?-z:z;
            W d[3];for(int j=0;j<3;j++)d[j]=(uint32_t)(x>>(32*j));
            for(int j=0;j<3;j++){
                W m=fac*d[j];
                r->sums[j+j]+=(U)m*d[j];
                for(int b=0;b<j;b++)r->sums[b+j]+=2*(U)m*d[b];
            }
            r->count++;
            r->mass+=fac;
        }
    }
    ASSERT(fgetc(f)==EOF&&feof(f)&&fclose(f)==0);
    *dest=bins;
    return 0;
}
