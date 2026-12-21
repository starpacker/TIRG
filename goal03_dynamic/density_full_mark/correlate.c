#include "combine.c"
API int moment(const char*path,int n,int second,double*out){
    FILE*f=fopen(path,"rb");REQUIRE(f);
    int cnt=0,hit=0;
    byte h[32];size_t stride=second?32:24;
    double a=0,b=0,c=0,d=0;
    while(fread(h,stride,1,f)){
        U key=pack(h,n)|((U)(n+1)<<56);
        U j=(key*11400714819323198485ULL)>>(64-bits);
        while(items[j].tag && items[j].tag!=key)j=(j+1)&(((U)1<<bits)-1);
        I t;memcpy(&t,h+stride-16,16);
        double x=t/1.e18,y=items[j].amp;
        cnt++;hit+=!!items[j].tag;
        int st=0;REQUIRE(minimum(h,n,&st)==pack(h,n));
        double var=st/48.,lambda=0;
        for(int i=0,r=1;i<n;i++){
            r=i && h[i]==h[i-1]?r+1:1;var*=r*500./s[h[i]];lambda+=s[h[i]]/500.;
        }
        double w=lambda*var;
        a+=w*x*x;b+=w*x*y;c+=w*y*y;d+=w*(x+y)*(x+y);
    }
    REQUIRE(feof(f) && !fclose(f));
    out[0]=a;out[1]=b;out[2]=c;out[3]=d;out[4]=cnt;out[5]=hit;
    return 0;
}
