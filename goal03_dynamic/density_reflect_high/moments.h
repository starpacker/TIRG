/* Angular moments of the transferred old/new-leg split, retaining actual momentum.
   Included in the temporary build of fiber.c immediately after orbit(). */
enum{LIM=950, FIELDS=8, ORG=16384};
static int angular[SIZE],kx[LIM],py[LIM],inBall[LIM],sum32[123],sum64[LIM],indRight[123];
static int degree[FIELDS]={4,3,3,2,2,1,1,0};
static double *mom0,*tail3,force[32768][FIELDS],pair0[SIZE],closed2[LIM][3],closed3[LIM];
static double *response;
static int rank0;
static inline int live(int n){return n>=-12&&n<=12;}
static inline int h64(int x,int y,int z){return x+64*y+4096*z;}
static inline int h32(int x,int y,int z){return x+32*y+1024*z;}
static int formAngles(const double*phi,int r,double*out){
    rank0=r;response=out;
    memcpy(force,phi,sizeof(force));
    memset(pair0,0,sizeof(pair0));memset(closed2,0,sizeof(closed2));memset(closed3,0,sizeof(closed3));
    memset(angular,-1,sizeof(angular));
    int n=0;
    for(int x=-6;x<=6;x++)for(int y=-6;y<=6;y++)for(int z=-6;z<=6;z++){
        int norm=x*x+y*y+z*z;
        if(norm>36)continue;
        REQUIRE(n<LIM);
        int p=h64(x,y,z),q=h32(x,y,z);
        angular[OFFSET+p]=n;
        kx[n]=norm;py[n]=q;sum64[n]=p;
        inBall[n]=look[OFFSET+p];n++;
    }
    for(int k=0;k<123;k++){
        indRight[k]=angular[OFFSET+w[k]];sum32[k]=py[indRight[k]];
        for(int j=0;j<123;j++)pair0[OFFSET+w[k]+w[j]]+=cov[k]*cov[j];
    }
    mom0=calloc((size_t)n*LIM*3*FIELDS,sizeof(double));
    tail3=calloc((size_t)123*LIM*2*FIELDS,sizeof(double));
    REQUIRE(mom0&&tail3);
    for(int x=0;x<n;x++)for(int k=0;k<123;k++){
        int q=OFFSET+sum64[x]-w[k];
        int l=look[q],b=inBall[x];
        if(l>=0){
            double a=cov[k]*cov[l],f=.09*(kin[k]+kin[l]-kx[x])-.412;
            closed2[x][0]+=a;closed2[x][1]+=a*f;closed2[x][2]+=a*f*f;
            for(int y=0;y<n;y++){
                double*z=mom0+((size_t)x*LIM+y)*3*FIELDS;
                const double *v=force[ORG+py[y]+sum32[k]];
                for(int j=0;j<FIELDS;j++){
                    z[j]+=2*a*v[j];z[j+FIELDS]+=2*a*f*v[j];z[j+2*FIELDS]+=2*a*f*f*v[j];
                }
            }
        }
        if(b>=0&&pair0[q]){
            double a=cov[k]*pair0[q];closed3[x]+=a;
            for(int y=0;y<n;y++){
                double*z=tail3+((size_t)b*LIM+y)*2*FIELDS;
                const double*p=force[ORG+py[y]+sum32[k]],*t=force[ORG+py[y]+py[x]-sum32[k]];
                for(int j=0;j<FIELDS;j++){z[j]+=3*a*p[j];z[j+FIELDS]+=3*a*t[j];}
            }
        }
    }
    return 0;
}
/* Each survivor subset has r old members. For a fixed removal count a at the
   next drift, its partners among the fresh legs have t=a-r members. */
static void tally(const byte*I,int n,int d,int x,int K0,double weight,
                  const double*B,const double*A,int block){
    double terms[3][FIELDS]={{0}};
    int wave[64]={0},fine[64]={0},r=rank0;
    for(unsigned s0=0;s0<(1U<<n);s0++){
        if(s0){
            int j=__builtin_ctz(s0),s1=s0&(s0-1);
            fine[s0]=fine[s1]+sum32[I[j]];wave[s0]=wave[s1]+w[I[j]];
        }
        int a=__builtin_popcount(s0);
        if(a>4)continue;
        int right=a<=3?angular[OFFSET+wave[s0]]:-1;
        for(int f0=0;f0<FIELDS;f0++){
            int t=degree[f0]-a;
            if(t<0||t>d)continue;
            if(!t||t==d){
                int arg=ORG+fine[s0]+(t?py[x]:0);
                double q=force[arg][f0];
                if(d==3)terms[0][f0]+=q*closed3[x];
                else if(d==2)for(int j=0;j<3;j++)terms[j][f0]+=q*closed2[x][j];
                else terms[0][f0]+=q;
            }else if(right>=0){
                if(d==3)terms[0][f0]+=tail3[(((size_t)inBall[x]*LIM+right)*2+t-1)*FIELDS+f0];
                else{
                    double*z=mom0+((size_t)x*LIM+right)*3*FIELDS+f0;
                    for(int j=0;j<3;j++)terms[j][f0]+=z[j*FIELDS];
                }
            }
        }
    }
    double*z=response+((size_t)block*64+K0)*r*r*FIELDS;
    for(int i=0;i<r;i++)for(int j=0;j<=i;j++){
        double*dest=z+(i*r+j)*FIELDS;
        double b=weight*B[i]*B[j];
        if(A){
            double a=weight*A[i]*A[j],mix=weight*(A[i]*B[j]+A[j]*B[i]);
            for(int u=0;u<FIELDS;u++)dest[u]+=b*terms[0][u]+a*terms[2][u]+mix*terms[1][u];
        }else for(int u=0;u<FIELDS;u++)dest[u]+=b*terms[0][u];
    }
}
static int highborn(const Word*src,int n,const double*coef){
    for(int u=0;u<n;u++){
        int m=src[u].n;
        if(m<4)continue;
        const byte*h=src[u].h;int k=0;
        for(int j=0;j<m;j++)k+=kin[h[j]];
        for(int j=0;j<m;j++){
            int x=h[j],q=indRight[x];
            byte y[7];memcpy(y,h,j);memcpy(y+j,h+j+1,m-j-1);
            const double*c=coef+(size_t)u*rank0;
            double scale=(double)m*(m+1)/cov[x];
            tally(y,m-1,3,q,k-kin[x],scale*(m+2)/36.,c,NULL,m-4);
            if(m==7){
                double zero[32]={0};
                tally(y,m-1,2,q,k-kin[x],scale,zero,c,4);
            }
        }
    }
    return 0;
}
