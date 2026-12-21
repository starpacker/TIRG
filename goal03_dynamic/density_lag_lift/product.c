/* Output contraction at one fixed camera k.
   Contract the vector P with grad g and g with grad P. */
#include "lag.c"
static L dg[B3];
static const L unit=(L)1<<20;
static const int *u1,*u2,*errw;
API int set_g(int n,Shift*row,const int*e1,const int*e2,const int*eb){
    u1=e1;u2=e2;errw=eb;
    for(int j=0;j<n;j++){
        REQUIRE(row[j].n==2);
        C0[rank4(row[j].x,2)]=row[j].a;
    }
    return 0;
}
API int set_grad(int k,int n,Shift*dp,int m,Shift*df){
    stem=k;
    memset(K0+B3*k,0,B3*sizeof(L));memset(dg,0,sizeof(dg));
    for(int j=0;j<n;j++){
        REQUIRE(dp[j].n<=3);
        int id=rank4(dp[j].x,dp[j].n);
        REQUIRE(!K0[k*B3+id]);
        K0[k*B3+id]=dp[j].a;
    }
    for(int j=0;j<m;j++){
        REQUIRE(df[j].n<=2);
        int id=rank4(df[j].x,df[j].n);
        REQUIRE(!dg[id]);dg[id]=df[j].a;
    }
    return 0;
}
static inline int kernel(byte*t,int d,I*ans,L*pad){
    I b=0,y=0,z=0,padexp=0;L er=0;
    for(int mask=0;mask<(1<<d);mask++){
        int m=__builtin_popcount(mask),n=d-m;
        if(m>4||n>3||(m>3&&n>2))continue;
        byte l[4],r[3];int il=0,ir=0,c=0,base=0;
        for(int j=0;j<d;j++){
            if(mask>>j&1)l[il++]=t[j];
            else{r[ir++]=t[j];c+=s[t[j]];base+=w[t[j]];}
        }
        for(int a=0;a<=3;a++){
            int u=m+a,v=n+a;
            int A=u<=3&&v<=3,B=u<=4&&v<=2;
            if(!A&&!B)continue;
            int end=1;
            for(int j=0;j<a;j++)end*=123;
            int mult=fac[u]*fac[v]/fac[a];
            er+=(L)mult*end*(A+B)*12;
            for(int p=0;p<end;p++){
                byte x[4],h[3],shared[3];int q=p,rate=c,sum=base;
                for(int j=0;j<m;j++)x[j]=l[j];
                for(int j=0;j<n;j++)h[j]=r[j];
                for(int j=0;j<a;j++){
                    x[m+j]=shared[j]=q%123;h[n+j]=122-shared[j];q/=123;
                    sum-=w[shared[j]];rate+=s[shared[j]];
                }
                int i=look[OFFSET+w[stem]-sum];
                if(i<0)continue;
                rate+=s[i];
                int X=rank4(x,u),Z=rank4(h,v);
                I t0=0;
                if(A)t0+=rounded(C0[X],K0[B3*stem+Z],shared,a);
                if(B)t0+=rounded(P0[X],dg[Z],shared,a);
                t0*=mult;
                REQUIRE(rate>=1487&&rate<=167948);
                b+=t0;
                y+=t0*u1[rate];
                z+=t0*u2[rate];
                padexp+=(t0<0?-t0:t0)*(errw[rate]+1);
            }
        }
    }
    if(b<0)b=-b;if(y<0)y=-y;if(z<0)z=-z;
    I mx=y>z?y:z;
    if(b*unit>mx)mx=b*unit;
    *ans=(mx+padexp+unit-1)/unit;*pad=er;
    return 0;
}
/* The names used here avoid the target of ordinary setup() in lag.c. */
API int check_kernel(int d,byte*t,L*dst){
    I x;L e;
    REQUIRE(!kernel(t,d,&x,&e));
    REQUIRE(x<((I)1<<58));
    dst[0]=(L)x;dst[1]=e;
    return 0;
}
static int pay(byte*t,int d){
    I x;L e;int rc=kernel(t,d,&x,&e);if(rc)return rc;
    x+=e;words++;
    REQUIRE(0<=x&&x<((I)1<<58));
    I val=x*x;
    int div=fac[d];
    for(int i=0,q=1;i<d;i++){
        q=i&&t[i]==t[i-1]?q+1:1;div*=q;
        int denom=s[t[i]];
        val=val/denom*500+(val%denom*500+denom-1)/denom;
    }
    val=(val+div-1)/div;
    int sum[64]={0};byte len[64]={0};
    for(int i=0;i<(1<<d);i++){
        if(i){
            int j=i&(i-1);
            sum[i]=sum[j]+w[t[__builtin_ctz(i)]];len[i]=len[j]+1;
        }
        I*p=raw[len[i]]+(OFFSET+sum[i]);
        REQUIRE(*p<((I)1<<124));*p+=val;
    }
    return 0;
}
static int joint(byte*t,int d,int n,int rem){
    if(n==d-2){
        int p=OFFSET+rem;
        for(int j=0;j<np[p];j++){
            if(n&&pa[p][j]<t[n-1])continue;
            t[n]=pa[p][j];t[n+1]=pb[p][j];
            int rc=pay(t,d);if(rc)return rc;
        }
        return 0;
    }
    for(int j=n?t[n-1]:0;j<123;j++){
        t[n]=j;
        int rc=joint(t,d,n+1,rem-w[j]);if(rc)return rc;
    }
    return 0;
}
API int price(int d,byte*dst,L*used){
    REQUIRE(d>=1&&d<=6);
    byte h[6]={stem};
    memset(raw,0,sizeof(raw));words=0;
    int rc=d==1?pay(h,d):joint(h,d,0,w[stem]);if(rc)return rc;
    int j=0;
    for(int l=0;l<=d;l++)for(int i=0;i<SIZE;i++)if(raw[l][i]){
        int z=i-OFFSET;
        REQUIRE(j<50000);
        byte*v=dst+24*j;
        memcpy(v,&l,4);memcpy(v+4,&z,4);memcpy(v+8,&raw[l][i],16);j++;
    }
    used[0]=words;used[1]=j;
    return 0;
}
