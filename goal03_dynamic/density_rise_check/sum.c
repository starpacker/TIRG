/* Old-side partial masses for the crossing terms, in positive integer bins. */
#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint8_t byte;
typedef uint64_t U;
#define TEST(x) do{if(!(x))return -__LINE__;}while(0)
#define ADD(a,b) TEST(!__builtin_add_overflow((a),(b),&(a)))
#define SIZE 2197
API int push(int n,int count,const byte*h,const U*y,const int*cls,const int*sq,const int*t,
       const int*rot,const int*code,const int*lut,U*out,U*diag){
    TEST(n==7||n==8);
    for(int i=0;i<count;i++,h+=n){
        int l=0;
        for(int j=0;j<n;j++){
            TEST(h[j]<123);
            l+=sq[h[j]];
            TEST(t[h[j]]==2||t[h[j]]==3);
        }
        TEST(y[i]<(1ULL<<53));
        for(int j=0;j<n;j++){
            int x=h[j],idx=73*cls[x]+l-sq[x];TEST(idx>=0&&idx<730);
            U *p=out+idx*2*SIZE;
            const int*r=rot+123*x;
            U Y=y[i]*(6/t[x]);
            ADD(diag[2*idx],y[i]);
            for(int a=0;a<n;a++)if(a!=j){
                int m=h[a],u=r[m];
                TEST(u>=-549&&u<=549);
                U W=Y*(6/t[m]);
                ADD(p[SIZE/2+u],W);
                for(int b=a+1;b<n;b++)if(b!=j){
                    int k=h[b];
                    U Z=W*(6/t[k]);
                    ADD(p[SIZE+SIZE/2+u+r[k]],Z);
                    for(int c=b+1;c<n;c++)if(c!=j){
                        int q=h[c];
                        int s=code[m]+code[k]+code[q];TEST(s>=-16384&&s<=16384);
                        int z=lut[s+16384];
                        if(z>=0)ADD(diag[2*idx+1],Z*(6/t[q])*t[z]);
                    }
                }
            }
        }
    }
    return 0;
}
