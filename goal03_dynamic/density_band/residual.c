/* Direct exact residual with 35-bit trimmed Cholesky proposal, no BLAS checks required. */
#include <stdint.h>
#ifdef _WIN32
__declspec(dllexport)
#endif
int audit(int n, const int64_t *G, const int64_t *L, int64_t *rows) {
    typedef __int128 Wide;
    if (n<1 || n>8192) return 0;
    const int64_t limit=(int64_t)1<<58;
    for(int i=0;i<n;i++){
        for(int k=0;k<n;k++) {
            int64_t x=L[i*n+k];
            if(x<-((int64_t)1<<45)||x>((int64_t)1<<45)||(k>i && x))return 0;
        }
        rows[i]=0;
    }
    for(int i=0;i<n;i++){
        const int64_t *a=L+i*n;
        for(int j=0;j<=i;j++){
            const int64_t *b=L+j*n;
            Wide d=(Wide)G[i*n+j]*((Wide)1<<30) - (i==j?limit:0);
            for(int k=0;k<=j;k++)d-=(Wide)a[k]*b[k];
            if(d<0)d=-d;
            if(d>=limit)return 0;
            rows[i]+=(int64_t)d;
            if(i>j)rows[j]+=(int64_t)d;
            if(rows[i]>=limit||rows[j]>=limit)return 0;
        }
    }
    return 1;
}
