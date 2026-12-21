/* Directed Wick kernels of Q=(L-q_i)D_i+2 delta_gamma Omega_i. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
static int k[123][3],code[123],idx[65537],N,m,I,H[5],nb[6];
static int fact[]={1,1,2,6,24,120};
static double bin[6][6][65537],norm0[6],norm1[6],bias,lin,q[123];
static int dot(int i,int j){return k[i][0]*k[j][0]+k[i][1]*k[j][1]+k[i][2]*k[j][2];}
static double D(int n,const int *a){
    switch(n){
        case 0:return bias;
        case 1:return lin;
        case 2:return -.412-.18*dot(a[0],a[1]);
        case 3:return -1./6;
        default:return 0;
    }
}
static double pair(int n,int s,int t,int *a,int *b){
    int j=0;
    double w=1.;
    for(int i=0;i<n;i++){j+=code[a[i]];if(i>=n-t)w/=q[a[i]];}
    assert(abs(j)<32768);
    j=idx[j+32768];
    if(j<0)return 0.;
    if(s==0)w*=lin;
    if(s==1)w*=-.824-.36*dot(j,b[0]);
    if(s==2)w*=-.5;
    return w*D(n,a);
}
static double coefficient(double lambda,double *g){
    double c=-(lambda+q[I])*D(m,H);
    for(int mask=0;mask<(1<<m);mask++){
        int a[5],b[5],na=0,nb=0;
        for(int i=0;i<m;i++)if((mask>>i)&1)a[na++]=H[i];else b[nb++]=H[i];
        for(int t=0;na+t<=3&&nb+t<=2;t++){
            double mass=0.;
            if(!t)mass=pair(na,nb,0,a,b);
            else for(int x=0;x<N;x++){
                a[na]=x;b[nb]=N-1-x;
                if(t==1)mass+=pair(na+1,nb+1,1,a,b);
                else for(int y=0;y<N;y++){
                     a[na+1]=y;b[nb+1]=N-1-y;
                     mass+=pair(na+2,nb+2,2,a,b);
                }
            }
            c+=mass*fact[na+t]*fact[nb+t]/(fact[m]*fact[t]);
        }
    }
    *g=c;
    if(m==2)for(int j=0;j<2;j++)c+=.04*q[H[j]]*(q[H[j]]-q[I]);
    return c;
}
static void visit(void){
    double lambda=0,w=fact[m],g;
    int r=0;
    for(int j=0;j<m;j++){
        lambda+=q[H[j]];
        r=j>0&&H[j]==H[j-1]?r+1:1;
        w/=q[H[j]]*r;
    }
    double c=coefficient(lambda,&g);
    norm0[m]+=g*g*w*fact[m];norm1[m]+=c*c*w*fact[m];nb[m]++;
    for(int mask=0;mask<(1<<m);mask++){
        int p=0,r=0;
        for(int j=0;j<m;j++)if((mask>>j)&1){p+=code[H[j]];r++;}
        assert(abs(p)<32768);
        bin[m][r][32768+p]+=c*c*w*fact[r]*fact[m-r]/fact[m];
    }
}
static void descend(int j,int start,int p){
    if(j==m-1){
        assert(abs(p)<32768);
        int a=idx[p+32768];
        if(a>=start){H[j]=a;visit();}
    }
    else for(int x=start;x<N;x++){H[j]=x;descend(j+1,x,p-code[x]);}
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
    for(m=1;m<=5;m++){
        descend(0,0,code[I]);
        printf("k %d %d %.17g %.17g\n",m,nb[m],norm0[m],norm1[m]);
        for(int r=0;r<=m;r++)for(int j=0;j<65537;j++)if(bin[m][r][j]>0.)
            printf("b %d %d %d %.17g\n",m,r,j-32768,bin[m][r][j]);
    }
    return 0;
}
