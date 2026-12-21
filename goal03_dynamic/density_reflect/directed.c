/* Directional estimator for an individual input rank. All coefficients are orbit sums. */
#include <math.h>
#include "../density_full_mark/gradient.c"
typedef struct{U key;double x;} In;
typedef struct{U key;double p,b;} Out;
static Out *tab;
static int used;
static int ins(const byte*h,int n,double p,double b){
    int st;
    U key=(n?(minimum(h,n,&st)|((U)n<<56)):1);
    U j=(key*11400714819323198485ULL)>>42;
    while(tab[j].key && tab[j].key!=key)j=(j+1)&4194303;
    if(!tab[j].key){tab[j].key=key;used++;}
    tab[j].p+=p;tab[j].b+=b;
    REQUIRE(used<3500000);
    return 0;
}
static double pair[82][SIZE];
static double pure[4][123][82],qv[123],iv[123],b0,b1;
static int kin[123];
static double q2(int x,int y,int z){
    return .09*(kin[y]+kin[z]-kin[x])-.412;
}
static int prepare(int m){
    b0=-.824-.824*.824*.824/6.;
    b1=1.974-.824*.824/2.;
    for(int x=0;x<123;x++){
        qv[x]=s[x]/500.;iv[x]=1/qv[x];kin[x]=(s[x]-1487)/4500;
        b0+=.18*kin[x]*iv[x]-.412*iv[x];
        b1-=.5*iv[x];
    }
    memset(pure,0,sizeof(pure));
    for(int e=0;e<=(m-1)*9;e++)
        for(int i=0;i<123;i++)for(int k=0;k<123;k++){
            int p=OFFSET+w[i]+w[k];
            pair[e][p]+=iv[i]*iv[k]/((m+1)*2.974+e*9+9*(kin[i]+kin[k]));
        }
    for(int x=0;x<123;x++)for(int i=0;i<123;i++){
        int p=OFFSET+w[x]-w[i],y=look[p];
        if(y>=0){
            double z=q2(x,y,i);
            for(int e=0;e<=9*m;e++)
                pure[2][x][e]+=iv[y]*iv[i]*z*z/((m+2)*2.974+e*9+9*(kin[y]+kin[i]));
        }
        for(int t=0;t<np[p];t++){
            int a=pa[p][t],b=pb[p][t];
            double g=iv[i]*iv[a]*iv[b]*(2-(a==b))/36.;
            for(int e=0;e<=9*m;e++)
                pure[3][x][e]+=g/((m+3)*2.974+e*9+9*(kin[i]+kin[a]+kin[b]));
        }
    }
    return 0;
}
API int collect(const In*input,int count,int m,int i){
    REQUIRE(m>=3&&m<=7);
    for(int j=0;j<count;j++){
        U key=input[j].key;
        if((key>>56)!=m)continue;
        byte h[8];h[m]=i;
        int p=w[i];
        for(int t=m-1;t>=0;t--){h[t]=key&127;key>>=7;p+=w[h[t]];}
        REQUIRE(!p && !accumulate(h,m+1,1,input[j].x));
    }
    return len;
}
static void omit(const byte*h,int n,int mask,byte*z){
    for(int i=0,t=0;i<n;i++)if(!(mask>>i&1))z[t++]=h[i];
}
API int stats5(int m,double*out,int use_reflect){
    REQUIRE(m>=3&&m<=7);
    tab=calloc(1<<22,sizeof(Out));
    REQUIRE(tab);
    used=0;memset(pair,0,sizeof(pair));
    prepare(m);
    for(int t=1;t<=len;t++){
        Cell*c=items+t;
        U tag=c->tag;
        int n=tag>>56,st,K=0,p=0;
        byte h[8];double z[8];
        for(int u=n-1;u>=0;u--){h[u]=tag&127;tag>>=7;}
        REQUIRE(n==m+1 && minimum(h,n,&st)==pack(h,n));
        double weight=st/48.,v=0,lambda=0,div=0;
        for(int u=0,r=0;u<n;u++){
            int i=h[u];r=(u && h[u-1]==i)?r+1:1;
            weight*=r*iv[i];K+=kin[i];p+=w[i];
            lambda+=qv[i];v+=c->early[u];div+=qv[i]*c->early[u];
        }
        REQUIRE(p==0 && fabs(v-c->all)<1e-10*(1+fabs(v)));
        double top=0;
        for(int u=0;u<n;u++){
            int i=h[u];
            z[u]=use_reflect?2*div/lambda-c->early[u]:c->early[u];
            top+=z[u]*b1;
            double tw=weight*qv[i]*z[u]*z[u];
            out[0]+=weight*qv[i]*c->early[u]*c->early[u];out[1]+=tw;
            out[2]+=tw*(m+1)*(m+2)*pure[2][i][K-kin[i]];
            out[3]+=tw*(m+1)*(m+2)*(m+3)*pure[3][i][K-kin[i]];
        }
        out[4]+=top*top*weight/lambda;
        out[5]+=div*div*weight/lambda;
        for(int u=0;u<n;u++){
            int i=h[u];
            byte a[8];
            if(i==61){
                omit(h,n,1<<u,a);
                REQUIRE(!ins(a,m,b0*z[u],0));
            }
            for(int v=0;v<u;v++){
                int j=h[v],q=OFFSET+w[i]+w[j],y=look[q],mask=(1<<u)|(1<<v);
                double t0=z[u]*iv[j]+z[v]*iv[i];
                omit(h,n,mask,a);
                REQUIRE(!ins(a,m-1,q==OFFSET?t0*b1:0.,-.5*t0));
                if(y>=0){
                    a[m-1]=y;
                    REQUIRE(!ins(a,m,2*(z[u]*iv[j]*q2(i,122-j,y)+z[v]*iv[i]*q2(j,122-i,y)),0));
                }
                for(int t=0;t<v;t++){
                    int k=h[t],b=q+w[k],l=look[b],mask1=mask|(1<<t);
                    double t1=t0*iv[k]+z[t]*iv[i]*iv[j];
                    if(l>=0){
                        omit(h,n,mask1,a);a[m-2]=l;
                        REQUIRE(!ins(a,m-1,-t1,0));
                        if(b==OFFSET){
                            double x=2*(z[u]*iv[j]*iv[k]*q2(i,j,k)+z[v]*iv[i]*iv[k]*q2(j,i,k)+z[t]*iv[i]*iv[j]*q2(k,i,j));
                            REQUIRE(!ins(a,m-2,x,0));
                        }
                    }
                    for(int r=0;r<t;r++){
                        int h0=h[r];
                        if(b+w[h0]!=OFFSET)continue;
                        omit(h,n,mask1|(1<<r),a);
                        REQUIRE(!ins(a,m-3,-t1*iv[h0]-z[r]*iv[i]*iv[j]*iv[k],0));
                    }
                }
            }
        }
    }
    for(int k=0;k<(1<<22);k++)if(tab[k].key){
        U key=tab[k].key;
        int n=key>>56,p=0,K=0,st=48;
        byte h[8];
        for(int j=n-1;j>=0;j--){h[j]=key&127;key>>=7;}
        REQUIRE(!n||minimum(h,n,&st)==pack(h,n));
        double weight=st/48.;
        for(int j=0,r=0;j<n;j++){
            int i=h[j];r=(j && h[j-1]==i)?r+1:1;
            weight*=r*iv[i];K+=kin[i];p+=w[i];
        }
        double x=tab[k].p,y=tab[k].b;
        REQUIRE(!x||!p);
        if(n)out[10+n]+=weight*x*x/(n*2.974+K*9);
        else out[10]+=x;
        if(y){
            REQUIRE(n==m-1);
            out[6]+=weight*y*y*(m+1)*m*pair[K][OFFSET-p];
        }
    }
    free(tab);return used;
}
API void cleanup5(void){free(heads);free(items);len=0;}
