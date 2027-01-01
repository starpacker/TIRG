// Integer sums for pixels.py, accelerated without changing the sign test.
#include <cstdint>
#include <climits>
#include <algorithm>
extern "C" int moments(int n,int h,int w,const uint8_t* frames,int64_t* out) {
    if(h>768||w>768||h*w>500000) return -1;
    for(int i=0;i<n;i++){
        const uint8_t* im=frames+i*h*w;
        int64_t t=0;
        for(int j=0;j<h*w;j++) t+=im[j];
        __int128 ac[2][8]={};
        for(int y=0;y<h;y++){
            int64_t Y=y-h/2;
            int64_t r[2][4]={};
            for(int j=0;j<w;j++){
                const int64_t x=j-w/2,v=int64_t(im[y*w+j])*h*w-t;
                for(int k=0;k<2;k++){
                    int64_t z=std::max(int64_t(0),k?-v:v);
                    r[k][0]+=z; r[k][1]+=z*x;
                    r[k][2]+=z*x*x; r[k][3]+=z*x*x*x;
                }
            }
            for(int k=0;k<2;k++){
                auto a=ac[k];auto rr=r[k];
                a[0]+=rr[0];a[1]+=rr[1];a[2]+=rr[0]*Y;
                a[3]+=rr[2];a[4]+=rr[0]*Y*Y;a[5]+=rr[1]*Y;
                a[6]+=rr[3];a[7]+=(__int128)rr[0]*Y*Y*Y;
            }
        }
        for(int k=0;k<2;k++) for(int j=0;j<8;j++){
            __int128 v=ac[k][j];
            if(v>INT64_MAX||v<INT64_MIN)return -1;
            *out++=(int64_t)v;
        }
    }
    return 0;
}
