/* Included after gram.c. Each link groups all possible derivatives of
   one complement slot set. No output enumeration and no time compression. */
typedef uint64_t U64;
static U64*rows6;
static int binom6[128][5],counts[5];
static const B *HH,*TT;
static const double *VV,*ZZ;
static int nu6;
static int index6(const B*X,int c){
    int rank=0;
    for(int j=0;j<c;j++)rank+=binom6[X[j]+j][j+1];
    return rank;
}
static int gather6(int side,int c,int n,int off,unsigned int *look){
    int l=6-side;
    const B*R=side?TT:HH;
    for(int k=0;k<n;k++,R+=l){
        for(int mask=1;mask<1<<l;mask++)if(__builtin_popcount(mask)==c){
            B X[4],rot;
            for(int j=0,u=0;j<l;j++)if((mask>>j)&1)X[u++]=R[j];
            int a=index6(X,c);
            if(!look[a]){
                int key=canon(X,c,&rot);
                for(int j=c-1;j>=0;j--){X[j]=key&127;key>>=7;}
                int r=index6(X,c);
                look[a]=((unsigned)r<<8)|rot;
            }
            int r=look[a]>>8;
            /* [0..25] previous link, [26..46] source, [47..52] subset, [53..60] symmetries. */
            U64 val=(U64)head[r]|((U64)(k+off)<<26)|((U64)mask<<47)|((U64)(look[a]&255)<<53);
            rows6[++used]=val;head[r]=used;
        }
    }
    return 0;
}
static void subtotal6(int first,int c,double*ans){
    B index[2][123],seen[2][123]={{0}};
    int n[2]={0};
    B X[4];
    for(int a=first;a;){
        U64 code=rows6[a];a=code&0x3ffffff;
        int src=(code>>26)&0x1fffff;
        const int mask=(code>>47)&63,rot=(code>>53)&255;
        int side=(src>=nu6);src-=side*nu6;
        const int l=6-side;
        const B*H=(side?TT:HH)+l*src;
        const double*vec=(side?ZZ:VV)+TIME*src;
        if(code==rows6[first]){
            int g=__builtin_ctz(rot),v=0;
            for(int j=0;j<l;j++)if(mask>>j&1){
                B b=sym[g*123+H[j]];
                int u=v++;while(u>0&&X[u-1]>b){X[u]=X[u-1];--u;}
                X[u]=b;
            }
        }
        int k0=0;
        double w=1./(choose(l-1,c)*ng);
        for(int j=0;j<l;j++)if(!(mask>>j&1)){w*=iv[H[j]];k0+=kin[H[j]];}
        for(int j=0;j<l;j++)if(!(mask>>j&1)){
            int x=H[j],mods=rot;
            double beta=w/iv[x],t=.09*beta*(k0-kin[x]);
            while(mods){
                int g=__builtin_ctz(mods);mods&=mods-1;
                int u=sym[g*123+x];
                if(!seen[side][u]){
                    index[side][n[side]++]=u;seen[side][u]=1;
                    memset(sum[side][u],0,sizeof(sum[side][u]));
                }
                double (*z)[TIME]=sum[side][u];
                for(int h=0;h<TIME;h++){z[0][h]+=beta*vec[h];z[1][h]+=t*vec[h];}
            }
        }
    }
    int p=wave[mark];
    double scale=(double)orbit(X,c)/permutation(X,c);
    for(int a=0;a<c;a++){p+=wave[X[a]];scale*=iv[X[a]];}
    for(int a=0;a<n[0];a++){
        int x=index[0][a];
        double (*A)[TIME]=sum[0][x];
        for(int b=0;b<=a;b++){
            int y=index[0][b];
            int pos=p+wave[x]+wave[y];
            double (*D)[TIME]=sum[0][y];
            double w=scale*(a==b?1.:2.);
            double M0=moment(c-2,0,pos);
            if(M0){
                double v=w*M0/36.;
                for(int h=0;h<TIME;h++)ans[h]+=v*A[0][h]*D[0][h];
            }
            if(c>=3){
                int j=c-3;
                double C0=w*moment(j,0,pos);
                if(!C0)continue;
                double C1=w*.09*moment(j,1,pos),C2=w*.0081*moment(j,2,pos);
                double u=-.412-.09*kin[y],v=-.412-.09*kin[x];
                for(int h=0;h<TIME;h++){
                    double a0=A[0][h],d0=D[0][h],a1=u*a0+A[1][h],d1=v*d0+D[1][h];
                    ans[TIME+h]+=C0*a1*d1+C1*(a0*d1+d0*a1)+C2*a0*d0;
                }
            }
        }
        for(int b=0;b<n[1];b++){
            int y=index[1][b];
            int pos=p+wave[x]+wave[y],j=c-2;
            double C0=-scale/6*moment(j,0,pos);
            if(!C0)continue;
            double C1=-scale*.09/6*moment(j,1,pos)+C0*(-.412-.09*kin[x]);
            double (*D)[TIME]=sum[1][y];
            for(int h=0;h<TIME;h++)ans[2*TIME+h]+=A[0][h]*(C0*D[1][h]+C1*D[0][h]);
        }
    }
}
API int fast6(int w0,int g,const B*grp,const int*w,const int*k,const double*s,const double*m,
    int c,int n1,int n2,const B*H,const B*T,const double*A,const double*B0,double*ans){
    mark=w0;ng=g;sym=grp;wave=w;kin=k;iv=s;sums=m;
    HH=H;TT=T;VV=A;ZZ=B0;nu6=n1;
    ENSURE(ng>=1&&ng<=8&&c>=2&&c<=5);
    if(c==5){
        for(int a=0;a<n1;a++,H+=6){
            double base=6./(orbit(H,6)*permutation(H,6)),z0=0,z1=0;
            for(int j=0;j<6;j++)base*=iv[H[j]];
            for(int j=0;j<6;j++){
                int x=H[j],p=wave[x];double v=-.412-.09*kin[x];
                z0+=base/iv[x]*moment(3,0,p)/36.;
                z1+=base/iv[x]*(v*v*moment(2,0,p)+.18*v*moment(2,1,p)+.0081*moment(2,2,p));
            }
            for(int h=0;h<TIME;h++){
                double z=A[a*TIME+h]*A[a*TIME+h];ans[h]+=z0*z;ans[TIME+h]+=z1*z;
            }
        }
        return 0;
    }
    for(int i=0;i<128;i++){
        binom6[i][0]=1;
        if(i)for(int j=1;j<=4;j++)binom6[i][j]=binom6[i-1][j]+binom6[i-1][j-1];
    }
    int entries=binom6[122+c][c],size=n1*choose(6,c)+n2*choose(5,c);
    ENSURE(n1+n2<(1<<21)&&size<(1<<26)&&entries<(1<<24));
    head=calloc(entries,sizeof(int));unsigned int*look=calloc(entries,sizeof(unsigned int));
    rows6=malloc((size_t)(size+1)*sizeof(U64));
    ENSURE(head&&look&&rows6);used=0;
    gather6(0,c,n1,0,look);gather6(1,c,n2,n1,look);
    free(look);
    ENSURE(size==used);
    for(int r=0;r<entries;r++)if(head[r])subtotal6(head[r],c,ans);
    free(head);free(rows6);
    return used;
}
