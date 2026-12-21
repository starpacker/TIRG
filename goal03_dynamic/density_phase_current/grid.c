/* Integer accumulation for the signed phase-current extension. */
#include <stdint.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define CHECK(c) do{if(!(c))return __LINE__;}while(0)
typedef __int128 I;
typedef int64_t L;
#define G ((L)1<<46)
API int grid(int n,int degree,const int *freq,const double*t,const double*r,const L*root,
             I*sum,L*labels){
    for(int i=0;i<n;i++){
        int d=freq[i]-degree*1487;
        CHECK(d>=0&&d%4500==0&&d<=4500*degree*9);
        int j=d/4500;
        CHECK(fabs(t[i])<8&&fabs(r[i])<8);
        L a=(L)(t[i]*G), b=(L)(r[i]*G);
        sum[4*j]+=(I)a*a;
        sum[4*j+1]+=(I)a*b;
        sum[4*j+2]+=(I)b*b;
        sum[4*j+3]++;
        labels[i]=(L)(((I)a*root[j])/((I)1<<48));
    }
    return 0;
}
API int accumulate(int n,const L*col,const L*tab,const L*labels,I*out){
    for(int j=0;j<n;j++){
        L k=col[j];
        CHECK(k!=0&&-7959<=k&&k<=7959);
        k=k<0?-k:k;
        CHECK(tab[j]>-(1LL<<48)&&tab[j]<(1LL<<48));
        CHECK(labels[j]>-(1LL<<54)&&labels[j]<(1LL<<54));
        out[k-1]+=(I)tab[j]*labels[j];
    }
    return 0;
}
