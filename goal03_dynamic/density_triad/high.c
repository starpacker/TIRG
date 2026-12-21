/* Exact entire rank-six and rank-seven incoming rows of a low-order test. */
#include "../density_spectrum/inward.c"
static FILE *save_rows;
static I amp2[M];
static I get_leg(const byte*H,int n,int a,int b,int c,I*second){
    int x=H[a],y=H[b],v=w[x]+w[y];
    if(c>=0)v+=w[H[c]];
    int p=look[OFFSET+v];if(p<0)return 0;
    byte u[5];int h=0,m=0;
    for(int i=0;i<n;i++)if(i!=a && i!=b && i!=c){
        u[h++]=H[i];m+=H[i]==p;
    }
    u[h++]=p;
    int st;
    U key=minimum(u,h,&st)|((U)h<<56);
    int j=addr(key),val;
    if(c>=0)val=-250*(x==H[c]?1:x==y||y==H[c]?3:6);
    else val=(x==y?1:2)*(135*((s[x]+s[y]-s[p]-1487)/4500)-618);
    *second=amp2[j]*val*(m+1);
    return amp[j]*val*(m+1);
}
static int term(byte *h,int n,U*stats){
    int stab;
    if(minimum(h,n,&stab)!=pack(h,n))return 0;
    REQUIRE(stab && 48%stab==0);
    I z=0,t=0;
    for(int l=0;l<n;l++){
        if(l && h[l]==h[l-1])continue;
        for(int b=l+1;b<n;b++){
            if(b>l+1 && h[b]==h[b-1])continue;
            for(int j=n==6?-1:b+1;j<n;j=(j<0?b+1:j+1)){
                if(j>b+1 && h[j]==h[j-1])continue;
                I y=0,x=get_leg(h,n,l,b,j,&y);
                REQUIRE(!__builtin_add_overflow(z,x,&z) && !__builtin_add_overflow(t,y,&t));
            }
        }
    }
    byte row[40]={0};
    memcpy(row,h,n);row[7]=48/stab;
    memcpy(row+8,&z,16);memcpy(row+24,&t,16);
    REQUIRE(fwrite(row,40,1,save_rows)==1);
    stats[0]++;stats[1]+=48/stab;stats[2]+=!!z;stats[3]+=!!t;
    return 0;
}
static int descend(byte*h,int u,int n,int sum,U*stats){
    if(u==n-2){
        int j=OFFSET-sum;
        for(int r=0;r<np[j];r++){
            if(pa[j][r]<h[u-1])continue;
            h[u]=pa[j][r];h[u+1]=pb[j][r];
            REQUIRE(!term(h,n,stats));
        }
        return 0;
    }
    for(int i=u?h[u-1]:0;i<123;i++){
        if(u?first[i]<h[0]:first[i]!=i)continue;
        int stab;
        h[u]=i;
        if(u && minimum(h,u+1,&stab)!=pack(h,u+1))continue;
        REQUIRE(!descend(h,u+1,n,sum+w[i],stats));
    }
    return 0;
}
API int run(const char*path,const byte*data,int size,U*stats){
    save_rows=fopen(path,"wbx");REQUIRE(save_rows);
    for(int i=0;i<size;i++){
        const byte*a=data+40*i;
        int n=a[7],st;
        REQUIRE(n==4 || n==5);
        U key=minimum(a,n,&st)|((U)n<<56);
        int j=addr(key);
        REQUIRE(!labels[j]);labels[j]=key;
        I v,z;memcpy(&v,a+8,16);memcpy(&z,a+24,16);
        REQUIRE(v<((I)1<<103) && v>-((I)1<<103) && z<((I)1<<103) && z>-((I)1<<103));
        amp[j]=v*st;amp2[j]=z*st;
    }
    byte H[7];
    REQUIRE(!descend(H,0,6,0,stats) && !descend(H,0,7,0,stats+4));
    REQUIRE(!fclose(save_rows));
    return 0;
}
