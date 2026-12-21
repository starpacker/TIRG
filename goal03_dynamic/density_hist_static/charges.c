/* One tagged row at a time. Coefficients ordered, unwhitened. */
#include "../density_hodge_product/product.c"
typedef struct {byte n,h[3],pad[4];L a;} Row;
static L left[B3],right[B3],alpha,count;
static L add0[B3];
static int maxi,keysum;
static I raw[6][SIZE];
static int fill(int n,Row*z,L*r){
    memset(r,0,sizeof(left));
    for(int i=0;i<n;i++){
        REQUIRE(z[i].n<=3);
        int v=rank4(z[i].h,z[i].n);
        REQUIRE(v<B3&&!r[v]);
        r[v]=z[i].a;
    }
    return 0;
}
API int extra(int n,Row*z){
    REQUIRE(sizeof(Row)==16);
    for(int j=0;j<5;j++){
        off[j]=j?off[j-1]+choose(121+j,j-1):0;
        for(int i=0;i<123;i++)code[j][i]=choose(i+j,j+1);
    }
    REQUIRE(off[4]==B3);
    C0=calloc(B3,sizeof(L));REQUIRE(C0);
    return fill(n,z,C0);
}
API int frame(int n,Row*z,int m,Row*y,int sum,L a){
    keysum=sum;alpha=a;maxi=m>0?2:3;
    REQUIRE(!fill(n,z,left));
    if(m>0)REQUIRE(!fill(m,y,right));
    return 0;
}
API int shift(int n,Row*z){return fill(n,z,add0);}
API int rawrow(byte*t,int d,L*answer){
    I x=d==1?alpha:0;L e=d==1;
    if(d<=3&&maxi==3){x+=(I)fac[d]*add0[rank4(t,d)];e+=fac[d];}
    for(int mask=0;mask<(1<<d);mask++){
        int m=__builtin_popcount(mask),n=d-m;
        if(m>2||n>maxi)continue;
        byte b[2],h[3];int ib=0,ih=0;
        for(int j=0;j<d;j++)if(mask>>j&1)b[ib++]=t[j];else h[ih++]=t[j];
        int end=1;
        for(int a=0;a+m<=2&&a+n<=maxi;a++,end*=123){
            int c=fac[a+m]*fac[a+n]/fac[a];
            e+=12*c*end;
            for(int j=0;j<end;j++){
                int g=j;
                byte l[2],r[3],p[2];
                for(int i=0;i<m;i++)l[i]=b[i];
                for(int i=0;i<n;i++)r[i]=h[i];
                for(int i=0;i<a;i++){p[i]=g%123;g/=123;l[m+i]=p[i];r[n+i]=122-p[i];}
                L u=left[rank4(l,m+a)];if(!u)continue;
                L v=(maxi==2?right:C0)[rank4(r,n+a)];
                x+=(I)c*rounded(u,v,p,a);
            }
        }
    }
    REQUIRE(x>-((I)1<<58)&&x<((I)1<<58));
    answer[0]=x;answer[1]=e;
    return 0;
}
static int add(byte*t,int d){
    L v[2];int rc=rawrow(t,d,v);if(rc)return rc;
    I x=(v[0]<0?-v[0]:v[0])+v[1];
    I m=x*x;int div=fac[d];
    for(int j=0,c=1;j<d;j++){
        c=j&&t[j-1]==t[j]?c+1:1;div*=c;
        int q=s[t[j]];
        m=m/q*500+(m%q*500+q-1)/q;
    }
    m=(m+div-1)/div;
    int sums[32]={0};byte lens[32]={0};
    for(int i=0;i<(1<<d);i++){
        if(i){
            int j=i&(i-1);
            sums[i]=sums[j]+w[t[__builtin_ctz(i)]];lens[i]=lens[j]+1;
        }
        I*p=&raw[lens[i]][OFFSET+sums[i]];
        REQUIRE(*p<((I)1<<124));*p+=m;
    }
    count++;
    return 0;
}
static int iter(byte*t,int d,int n,int sum){
    if(n==d-2){
        int q=OFFSET+sum;
        for(int k=0;k<np[q];k++){
            if(n&&pa[q][k]<t[n-1])continue;
            t[n]=pa[q][k];t[n+1]=pb[q][k];
            int rc=add(t,d);if(rc)return rc;
        }
        return 0;
    }
    for(int j=n?t[n-1]:0;j<123;j++){
        t[n]=j;
        int rc=iter(t,d,n+1,sum-w[j]);if(rc)return rc;
    }
    return 0;
}
API int result(int d,byte*out,L*rows){
    REQUIRE(d>=0&&d<=maxi+2);
    byte t[5];count=0;memset(raw,0,sizeof(raw));
    if(d==0){if(!keysum)REQUIRE(!add(t,0));}
    else if(d==1){int i=look[keysum+OFFSET];if(i>=0){t[0]=i;REQUIRE(!add(t,1));}}
    else REQUIRE(!iter(t,d,0,keysum));
    int j=0;
    for(int l=0;l<=d;l++)for(int k=0;k<SIZE;k++)if(raw[l][k]){
        int i=k-OFFSET;
        REQUIRE(j<50000);
        byte*v=out+24*j;
        memcpy(v,&l,4);memcpy(v+4,&i,4);memcpy(v+8,&raw[l][k],16);j++;
    }
    rows[0]=count;rows[1]=j;return 0;
}
