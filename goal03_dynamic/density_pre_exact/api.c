API int gather(const B*T,int b,const B*J,int m,int mode,U*stats,U*out,int cap){
    CHECK(1<=b && b+m<=3 && mode>=0 && mode<=2 && ((!m)==(!mode)));
    memset(counts,0,sizeof(counts));memset(ids,0,sizeof(ids));
    nlabels=0;mid=m;memcpy(middle,J,m);lmode=mode;passno=0;
    CHECK(!drift(T,b,1,0,1,0));
    memcpy(stats,counts,sizeof(counts));
    CHECK(nlabels<=cap);
    for(int j=0;j<nlabels;j++)out[j]=label[j+1].key;
    return nlabels;
}
API int push(const B*T,int b,const B*v,int n){
    CHECK(!passno && n==nlabels);
    passno=1;
    for(int j=0;j<n;j++)memcpy(&label[j+1].val,v+16*j,16);
    U total=counts[2];
    CHECK(!drift(T,b,1,0,1,0));
    CHECK(counts[2]==2*total);
    return 0;
}
/* Capture the previous binary64 in integer arithmetic on the same fixed grid. */
static int old_value(const B*src,int bits,I*x,U*r){
    U a;memcpy(&a,src,8);
    int e=(a>>52)&2047;
    U m=a&((1ULL<<52)-1);
    *r=0;*x=0;
    if(!e && !m)return 0;
    CHECK(e<2047);
    if(e)m+=1ULL<<52;else e=1;
    int k=e-1023-52+bits;
    CHECK(k<=73);
    if(k>=0)*x=(I)m<<k;
    else{
        *x=k<=-53?0:m>>(-k);
        *r=1;
    }
    if(a>>63)*x=-*x;
    return 0;
}
API int close_rows(const B*raw,int n,B*out,int bits,B*summary){
    CHECK(n==numrows);
    I sumrad[8]={0},mxrad[8]={0},sumold[8]={0},mxold[8]={0},mxabs[8]={0};
    I L2[8]={0},L2old[8]={0};
    for(int j=1;j<=n;j++){
        const Cell*d=table+j;
        const B*w=raw+16*(j-1);
        B*p=out+32*(j-1);
        int k=w[0];CHECK(d->r);
        memcpy(p,w,8);memcpy(p+8,&d->a,16);memcpy(p+24,&d->r,8);
        I u;U add;
        CHECK(!old_value(w+8,bits,&u,&add));
        CHECK(d->a>-((I)1<<124) && d->a<((I)1<<124));
        I diff=(u<d->a?d->a-u:u-d->a)+d->r+add;
        I x=d->a>0?d->a:-d->a;
        /* Bound unsymmetrized Gaussian norm. Dropping 1/orbit is conservative. */
        U variance=1ULL<<44;
        for(int h=0;h<k;h++){
            int q=1487+4500*K[w[h+1]],a=1+cnt(w+1,h,w[h+1]);
            variance=(variance*a*500+q-1)/q;
        }
        I r0=1LL<<(bits-62),z0=(d->r+r0-1)/r0,z1=(diff+r0-1)/r0,s0,s1;
        CHECK(!__builtin_mul_overflow(z0,z0,&s0) && !__builtin_mul_overflow(z1,z1,&s1));
        CHECK(!__builtin_mul_overflow(s0,variance,&s0) && !__builtin_mul_overflow(s1,variance,&s1));
        CHECK(!__builtin_add_overflow(L2[k],s0,&L2[k]));
        CHECK(!__builtin_add_overflow(L2old[k],s1,&L2old[k]));
        if(x>mxabs[k])mxabs[k]=x;
        if(diff>mxold[k])mxold[k]=diff;
        if(d->r>mxrad[k])mxrad[k]=d->r;
        CHECK(!__builtin_add_overflow(sumrad[k],d->r,&sumrad[k]));
        CHECK(!__builtin_add_overflow(sumold[k],diff,&sumold[k]));
    }
    memcpy(summary,sumrad,128);memcpy(summary+128,mxrad,128);
    memcpy(summary+256,sumold,128);memcpy(summary+384,mxold,128);
    memcpy(summary+512,mxabs,128);
    memcpy(summary+640,L2,128);memcpy(summary+768,L2old,128);
    return 0;
}
