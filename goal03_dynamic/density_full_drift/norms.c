#include "drive.c"
API int weight(const Pair*p,int n,double*out){
    for(int i=0;i<n;i++){
        U tag=p[i].tag;
        int m=tag>>56;byte h[8];
        if(!m)continue;
        REQUIRE(m<=8);
        for(int j=m-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
        int st;
        REQUIRE(minimum(h,m,&st)==pack(h,m));
        int total=0,key=0;
        double val=st/48.;
        for(int j=0,l=0;j<m;j++){
            l=j&&h[j]==h[j-1]?l+1:1;
            total+=s[h[j]];val*=l*500./s[h[j]];key+=w[h[j]];
        }
        REQUIRE(!key);
        out[2*i]=val;out[2*i+1]=total/500.;
    }
    return 0;
}
