/* Optional signed adjoint cross and stream of standardized source coordinates */
static double *gv;
static FILE *outsrc;
API int startjoin(double*g,const char *path){
    gv=g;outsrc=fopen(path,"wbx");
    REQUIRE(outsrc);return 0;
}
API int endjoin(void){return fclose(outsrc);}
static int spool(byte*h,int n,int orbit,double q,double rate,double*z){
    int mult=1;
    for(int i=1,b=1;i<n;i++){
        b=h[i-1]==h[i]?b+1:1;
        mult*=b;
    }
    double R=0;
    for(int i=0;i<n-2;i++)for(int j=i+1;j<n-1;j++)for(int k=j+1;k<n;k++){
        int p=w[h[i]]+w[h[j]]+w[h[k]];
        int firststep=n==7?-1:k+1;
        if(n==8&&i)continue;
        for(int l=firststep;l<(n==7?0:n);l++){
            if(p+(l<0?0:w[h[l]]))continue;
            int st,u=0;
            byte a[4]={h[i],h[j],h[k],l<0?0:h[l]},b[4];
            for(int f=0;f<n;f++)if(f!=i&&f!=j&&f!=k&&f!=l)b[u++]=h[f];
            int s0=slot(words,minimum(a,n-4,&st)|((U)(n-4)<<56))->pos-1;
            int s1=slot(words,minimum(b,4,&st)|((U)4<<56))->pos-1;
            REQUIRE(u==4&&s0>=0&&s1>=0);
            double x=en[a[0]],y=en[a[1]],t=en[a[2]],v=x+y+t+(l<0?0:en[a[3]]);
            double d=l<0?(v*(v-44.174)-2*(x*x+y*y+t*t))/50:-v;
            R+=d*gv[s1]-(rate-v)*gv[s0];
        }
    }
    /* q = orbit*multiplicity*product(1/en); z is per unoriented sorted word */
    byte buf[24]={0};
    memcpy(buf,h,n);buf[7]|=n==7?128:0;
    int f=(int)round(rate*500);
    /* frequency and orbit omitted; recompute from stored canonical word */
    double s=sqrt(q/rate);
#ifdef ADD_SOURCE
    int fail=add_source(h,n,orbit,z);
    if(fail)return fail;
#endif
    R*=s/mult;
    memcpy(buf+8,&R,8);
    double x=z[0]*s;memcpy(buf+16,&x,8);
    REQUIRE(fwrite(buf,24,1,outsrc)==1);
    return 0;
}
