/* Injected in place of scalar collect() in the original signed gram. */
typedef struct{U id;double base,mark[8],z;} Vector;
static int collect(const byte*path,int count,int n,int f){
    int patterns[256],len=0;
    for(int m=1;m<(1<<n);m++)if(__builtin_popcount(m)==n-f)patterns[len++]=m;
    FILE*fp=fopen((const char*)path,"rb");REQUIRE(fp);
    Vector v;int read=0;
    while(fread(&v,sizeof(v),1,fp)){
        if(v.id>>56!=n)continue;
        U key=v.id;
        byte h[8];double modes[123];
        for(int i=n-1;i>=0;i--){
            int x=key&127;key>>=7;
            h[i]=x;
            double value=v.base-v.mark[i]+v.z;
            REQUIRE(!value || (fabs(value)>=0x1p-150 && fabs(value)<0x1p40));
            if(i<n-1 && x==h[i+1])REQUIRE(modes[x]==value);
            modes[x]=value;
        }
        double scale=1;
        for(int j=0,t=1;j<n;j++){
            REQUIRE(h[j]<123 && (!j||h[j]>=h[j-1]));
            if(j && h[j-1]==h[j])t++;else t=1;
            scale*=t;
        }
        for(int j=0;j<len;j++)REQUIRE(!post(h,n,f,patterns[j],scale,modes));
        read++;
    }
    REQUIRE(feof(fp) && !fclose(fp) && read==count);
    return 0;
}
