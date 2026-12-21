/* Build rank 0:2 vector primitive h = grad H^{-1}Q_{1:3}, then
   Z=sum_j |h_ij|^2 and Z'=sum_j |h_ij-2 Omega_ij|^2 via contractions. */
#define main oldmain
#include "kernel.c"
#undef main
typedef struct{int n,a,b;double x;} Row;
static Row R[123][140];static int size[123];
static double Z[5][123*123*123];
static void word(int n,int*a,double v){
    if(n==0){Z[0][0]+=v;return;}
    for(int j=1;j<n;j++)for(int l=j;l>0&&a[l-1]>a[l];l--){int x=a[l-1];a[l-1]=a[l];a[l]=x;}
    int u=0,key=0;
    for(int i=0;i<n;i++){u+=code[a[i]];if(i<n-1)key=key*N+a[i];}
    assert(!u);Z[n][key]+=v;
}
static void fill(int use){
    for(int j=0;j<N;j++){
        size[j]=0;H[0]=j;
        for(m=1;m<=3;m++)for(int a=0;a<(m==3?N:1);a++){
            if(m==1&&j!=I)continue;
            if(m==3)H[1]=a;
            if(m>1){
                H[m-1]=idx[32768+code[I]-code[j]-(m==3?code[a]:0)];
                if(H[m-1]<0)continue;
            }
            double g=0.,lam=0.;
            for(int y=0;y<m;y++)lam+=q[H[y]];
            double c=m/lam*coefficient(lam,&g);
            if(use&&m==2)c-=.08*(q[j]-q[I]);
            assert(size[j]<140);
            R[j][size[j]++]=(Row){m-1,H[1],H[2],c};
        }
        for(int ia=0;ia<size[j];ia++)for(int ib=0;ib<size[j];ib++){
            Row a=R[j][ia],b=R[j][ib];double v=a.x*b.x;
            int w[4]={a.a,a.b};w[a.n]=N-1-b.a;w[a.n+1]=N-1-b.b;
            word(a.n+b.n,w,v);
            if(a.n*b.n&&a.a==b.a){
                int t[2]={a.b,N-1-b.b};if(a.n==1)t[0]=t[1];
                word(a.n+b.n-2,t,v*a.n*b.n/q[a.a]);
                if(a.n==2&&b.n==2&&a.b==b.b)word(0,t,2*v/(q[a.a]*q[a.b]));
            }
        }
    }
}
static void fold(void){
    double mu=Z[0][0];
    printf("u %.17g\n",mu);Z[0][0]=0;
    int last=1;
    for(m=1;m<=4;m++){
        for(int j=0;j<last;j++)if(Z[m][j]!=0){
            int p=0,t=j;
            for(int r=m-2;r>=0;r--){H[r]=t%N;t/=N;p+=code[H[r]];}
            H[m-1]=idx[32768-p];
            assert(H[m-1]>=0);
            int l=0;
            double c=Z[m][j]*Z[m][j]/fact[m];
            for(int h=0;h<m;h++){
                l=(h&&H[h]==H[h-1])?l+1:1;
                c*=l/q[H[h]];
            }
            for(int mask=0;mask<1<<m;mask++){
                int u=0,r=0;
                for(int h=0;h<m;h++)if(mask>>h&1){u+=code[H[h]];r++;}
                bin[m][r][32768+u]+=c*fact[r]*fact[m-r]/fact[m];
            }
            Z[m][j]=0;
        }
        for(int r=0;r<=m;r++){
            double hi=0;
            for(int j=0;j<65537;j++){if(bin[m][r][j]>hi)hi=bin[m][r][j];bin[m][r][j]=0;}
            printf("z %d %d %.17g\n",m,r,hi);
        }
        last*=N;
    }
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    int K=atoi(argv[1]),limit=atoi(argv[2]);
    for(int j=0;j<65537;j++)idx[j]=-1;
    bias=-.824-.824*.824*.824/6;lin=1.974-.824*.824/2;
    for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
        int a=x*x+y*y+z*z;
        if(a>limit)continue;
        k[N][0]=x;k[N][1]=y;k[N][2]=z;
        code[N]=1024*x+32*y+z;
        idx[32768+code[N]]=N;
        q[N]=2.974+9*a;
        bias+=(.18*a-.412)/q[N];lin-=.5/q[N];
        if(!x&&y>=0&&y<=z&&a==K)I=N;
        N++;
    }
    assert(limit<=9&&q[I]==2.974+9*K);
    for(int t=0;t<2;t++){fill(t);fold();}
    return 0;
}
