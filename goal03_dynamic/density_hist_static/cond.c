#include "charges.c"
static double btmp[6][5][5][32768];
static int ZER=61;
API int mode(int n,Row*z){
    memset(C0,0,off[3]*sizeof(L));
    for(int i=0;i<n;i++){
        int r=rank4(z[i].h,z[i].n);
        REQUIRE(r<off[3]);C0[r]=z[i].a;
    }
    return 0;
}
static int payc(byte*t,int d){
    int qr=5-d;
    double norm=1./fac[d];
    int z[5];
    for(int j=0,h=1;j<d;j++){
        if(t[j]==ZER)return 0;
        h=j&&t[j]==t[j-1]?h+1:1;
        norm*=500./s[t[j]]/h;
        int k=w[t[j]];int a=(k+2048+8)>>12;k-=4096*a;int b=(k+32)>>6;k-=64*b;
        z[j]=a*1024+b*32+k;
    }
    double c[5]={0};
    for(int r=0;r<=qr;r++){
        byte a[5];memcpy(a,t,d);
        for(int j=0;j<r;j++)a[d+j]=ZER;
        L v[2];int rc=rawrow(a,d+r,v);if(rc)return rc;
        c[r]=(double)v[0]/GRID/fac[r];
    }
    int sums[32]={0},lens[32]={0};
    for(int i=0;i<(1<<d);i++){
        if(i){int j=i&(i-1);sums[i]=sums[j]+z[__builtin_ctz(i)];lens[i]=lens[j]+1;}
        for(int r=0;r<=qr;r++)for(int l=0;l<=qr;l++)
            btmp[lens[i]][r][l][16384+sums[i]]+=norm*c[r]*c[l];
    }
    return 0;
}
static int full(byte*t,int d,int n,int sum){
    if(n==d-2){
        int q=OFFSET+sum;
        for(int k=0;k<np[q];k++){
            if(n&&pa[q][k]<t[n-1])continue;
            t[n]=pa[q][k];t[n+1]=pb[q][k];
            int rc=payc(t,d);if(rc)return rc;
        }
        return 0;
    }
    for(int j=n?t[n-1]:0;j<123;j++){
        if(j==ZER)continue;
        t[n]=j;
        int rc=full(t,d,n+1,sum-w[j]);if(rc)return rc;
    }
    return 0;
}
API int cond(int d,int*pl,double*out,L*count){
    memset(btmp,0,sizeof(btmp));
    byte t[5]={look[OFFSET+keysum]};
    if(d==1)REQUIRE(!payc(t,d));else REQUIRE(!full(t,d,0,keysum));
    int j=0;
    for(int r=0;r<=d;r++)for(int i=0;i<32768;i++){
        int ok=0;
        for(int h=0;h<=5-d;h++)ok|=(btmp[r][h][h][i]!=0.);
        if(!ok)continue;
        REQUIRE(j<30000);
        pl[2*j]=r;pl[2*j+1]=i-16384;
        for(int a=0;a<=5-d;a++)for(int b=0;b<=5-d;b++)
            out[j*25+5*a+b]=btmp[r][a][b][i];
        j++;
    }
    *count=j;return 0;
}
