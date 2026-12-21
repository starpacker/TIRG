/* Append the fixed earlier slots only to the surviving I before the final
   symmetrization. Derivative and contracted positions remain original. */
static int nv;
static byte mark1,mark2;
API int set_early(int a,int b){
    REQUIRE(a>=0&&a<123&&b<123&&a!=b);
    mark1=a;mark2=b;nv=b>=0?2:1;
    return 0;
}
static int add_early(byte*y,int n){
    y[n]=mark1;
    if(nv==2)y[n+1]=mark2;
    return n+nv;
}
static int highborn(const Word*src,int n,const double*coef){
    for(int u=0;u<n;u++){
        int m=src[u].n+nv;
        if(m<4)continue;
        REQUIRE(m<=7);
        const byte*h=src[u].h;
        int k=kin[mark1]+(nv==2?kin[mark2]:0);
        for(int j=0;j<m-nv;j++)k+=kin[h[j]];
        for(int j=0;j<m-nv;j++){
            int x=h[j],q=indRight[x];
            byte y[7];memcpy(y,h,j);memcpy(y+j,h+j+1,m-nv-j-1);
            int n0=m-nv-1;
            REQUIRE(add_early(y,n0)==m-1);
            const double*c=coef+(size_t)u*rank0;
            double scale=(double)m*(m+1)/cov[x];
            for(int t=0;t<nv;t++){
                int v=y[n0+t],cnt=1;
                for(int l=0;l<n0;l++)cnt+=(v==y[l]);
                scale*=cov[v]*cnt;
            }
            tally(y,m-1,3,q,k-kin[x],scale*(m+2)/36.,c,NULL,m-4);
            if(m==7){
                double zero[32]={0};
                tally(y,m-1,2,q,k-kin[x],scale,zero,c,4);
            }
        }
    }
    return 0;
}
static int transfer(const Word*src,int n,double*coef,int r,int mark){
    int a0[32],b0[32],t=0;
    for(int i=0;i<7;i++)for(int j=0;j<i;j++){a0[t]=i;b0[t]=j;t++;}
    for(int u=0;u<n;u++){
        const byte*h=src[u].h;
        int l=src[u].n,m=l+nv;
        if(m<5)continue;
        REQUIRE(m<=7);
        int st,k=0,p=w[mark]+w[mark1]+(nv==2?w[mark2]:0);
        double wt=orbit(h,l,&st,&k,&p);
        REQUIRE(!p && wt>0);
        double*a=coef+u*r;double y=1/sqrt(wt);
        for(int j=0;j<r;j++)a[j]*=y;
        if(m<=6)for(int i=0;i<l;i++){
            byte g[6];memcpy(g,h,i);memcpy(g+i,h+i+1,l-i-1);
            REQUIRE(add_early(g,l-1)==m-1 && !post(g,m-1,u,i));
        }
        if(m>=6)for(int i=0;i<l*(l-1)/2;i++){
            int x=a0[i],y=b0[i];
            byte g[6];
            for(int j=0,e=0;j<l;j++)if(j!=x && j!=y)g[e++]=h[j];
            REQUIRE(add_early(g,l-2)==m-2 && !post(g,m-2,u,7+i));
            if(m==7){
                int t0=look[OFFSET+w[h[x]]+w[h[y]]];
                if(t0>=0){g[5]=t0;REQUIRE(!post(g,6,u,28+i));}
            }
        }
    }
    return 0;
}
