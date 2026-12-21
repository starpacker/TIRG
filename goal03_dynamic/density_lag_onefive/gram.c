/* Signed Gram of two homogeneous derivatives whose uncontracted births
   have lengths d,e in {2,3}. Common new slots j, common old slots c. */
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
#define ENSURE(x) do{if(!(x))return -__LINE__;}while(0)
typedef uint8_t B;
enum {TIME=30, ORIGIN=16384, SIZE=1<<21};
typedef struct {int src,next; B wave,kin,rot,side; double v;} Row;
static const B *sym;
static int ng,mark;
static int fact[8]={1,1,2,6,24,120,720,5040};
static int choose(int a,int b){return fact[a]/fact[b]/fact[a-b];}
static int canon(const B*X,int c,B*rot){
    int best=SIZE;
    B ok=0;
    for(int g=0;g<ng;g++){
        B H[4];
        for(int j=0;j<c;j++){
            B v=sym[g*123+X[j]];int t=j;
            while(t&&H[t-1]>v){H[t]=H[t-1];t--;}
            H[t]=v;
        }
        int key=0;
        for(int j=0;j<c;j++)key=128*key+H[j];
        if(key<best){best=key;ok=0;}
        if(key==best)ok|=1<<g;
    }
    *rot=ok;
    return best;
}
static int permutation(const B*X,int c){
    int perm=fact[c],n=0;
    for(int j=0;j<c;j++){n=j&&X[j-1]==X[j]?n+1:1;perm/=n;}
    return perm;
}
static int *head;
static Row*list;
static int used;
static const int *wave,*kin;
static const double *iv,*sums;
static void gather(int side,int m,int c,const B*R,int N){
    int l=m+1;
    for(int k=0;k<N;k++,R+=l){
        for(int proj=0;proj<(1<<l);proj++)if(__builtin_popcount(proj)==c){
            B X[4],rot;
            int n=0,en=0;
            double q=1;
            for(int j=0;j<l;j++){
                int x=R[j];
                if(proj>>j&1)X[n++]=x;
                else{en+=kin[x];q*=iv[x];}
            }
            int key=canon(X,c,&rot);
            double coef=q/(permutation(X,c)*choose(m,c)*ng);
            for(int j=0;j<l;j++)if(!(proj>>j&1)){
                int x=R[j];
                list[used]=(Row){k,head[key],x,en-kin[x],rot,side,coef/iv[x]};
                head[key]=used++;
            }
        }
    }
}
static inline double moment(int j,int t,int p){
    if(p<=-ORIGIN||p>=ORIGIN)return 0;
    return sums[((j*3+t)*2+1)*ORIGIN+p];
}
static inline int orbit(const B*X,int n){
    int fixed=0;
    for(int g=0;g<ng;g++){
        B H[6];
        for(int j=0;j<n;j++){
            B v=sym[g*123+X[j]];int t=j;
            while(t&&H[t-1]>v){H[t]=H[t-1];t--;}
            H[t]=v;
        }
        if(!memcmp(X,H,n))fixed++;
    }
    return ng/fixed;
}
static double sum[2][123][2][TIME];
static void bilinear(int key,int c,int d,int e,int j,const double*A,const double*B0,double*ans){
    int p=wave[mark];double nu=1;
    B X[4]={0},rot;
    for(int t=0;t<c;t++){
        int x=key>>(7*t)&127;
        X[c-1-t]=x;p+=wave[x];nu*=iv[x];
    }
    nu*=orbit(X,c)*permutation(X,c);
    B index[2][123],seen[2][123]={{0}};
    int n[2]={0};
    for(int k=head[key];k>=0;k=list[k].next){
        const Row*r=list+k;
        int side=r->side;
        const double*vec=(side?B0:A)+(size_t)r->src*TIME;
        int linear=(side?d:e)==2;
        int mask=r->rot;
        while(mask){
            int g=__builtin_ctz(mask);mask&=mask-1;
            int x=sym[g*123+r->wave];
            if(!seen[side][x]){
                index[side][n[side]++]=x;seen[side][x]=1;
                memset(sum[side][x],0,sizeof(sum[side][x]));
            }
            double (*z)[TIME]=sum[side][x];
            for(int h=0;h<TIME;h++)z[0][h]+=r->v*vec[h];
            if(linear){
                double v=.09*r->v*r->kin;
                for(int h=0;h<TIME;h++)z[1][h]+=v*vec[h];
            }
        }
    }
    int bside=(d==e?0:1);
    for(int ai=0;ai<n[0];ai++)for(int bi=0;bi<n[bside];bi++){
        int x=index[0][ai],y=index[bside][bi];
        int pos=p+wave[x]+wave[y];
        double C0=moment(j,0,pos);
        if(!C0)continue;
        double C1=.09*moment(j,1,pos),C2=.0081*moment(j,2,pos);
        double a0=e==2?-.412-.09*kin[y]:-1./6;
        double b0=d==2?-.412-.09*kin[x]:-1./6;
        double (*U)[TIME]=sum[0][x],(*V)[TIME]=sum[bside][y];
        if(d==3&&e==3){
            double value=nu*C0/36.;
            for(int h=0;h<TIME;h++)ans[h]+=value*U[0][h]*V[0][h];
        }else for(int h=0;h<TIME;h++){
            double av=a0*U[0][h]+U[1][h],bv=b0*V[0][h]+V[1][h];
            double da=e==2?U[0][h]:0.,db=d==2?V[0][h]:0.;
            ans[h]+=nu*(C0*av*bv+C1*(da*bv+db*av)+C2*da*db);
        }
    }
}
API int contraction(int w0,int g,const B*grp,const int*w,const int*k,const double*s,const double*m,
    int n,int d,int e,int j,int n1,int n2,const B*H,const B*T,const double*A,const double*B0,double*ans){
    mark=w0;ng=g;sym=grp;wave=w;kin=k;iv=s;sums=m;
    int a=n-d,b=n-e,c=n-d-e+j;
    ENSURE(ng>=1&&ng<=8&&a<=4&&b<=4&&c>=0&&c<=4);
    if(c==4){
        ENSURE(d==e&&j==e);
        for(int i=0;i<n1;i++,H+=5){
            double base=1./orbit(H,5),scale=0;
            for(int l=0;l<5;l++)base*=iv[H[l]];
            base*=fact[5]/permutation(H,5)/24.;
            for(int l=0;l<5;l++){
                int x=H[l],p=wave[x];
                double D0=moment(d,0,p);
                double v=-.412-.09*kin[x];
                double D2=v*v*D0+.18*v*moment(d,1,p)+.0081*moment(d,2,p);
                scale+=base/iv[x]*(d==3?D0/36.:D2);
            }
            for(int h=0;h<TIME;h++)ans[h]+=scale*A[i*TIME+h]*A[i*TIME+h];
        }
        return 0;
    }
    int size=n1*(a+1)*choose(a,c)+(d==e?0:n2*(b+1)*choose(b,c));
    head=malloc(SIZE*sizeof(int));list=malloc((size_t)size*sizeof(Row));
    ENSURE(head&&list);
    memset(head,255,SIZE*sizeof(int));used=0;
    gather(0,a,c,H,n1);
    if(d!=e)gather(1,b,c,T,n2);
    ENSURE(size==used);
    for(int key=0;key<SIZE;key++)if(head[key]>=0)bilinear(key,c,d,e,j,A,B0,ans);
    free(head);free(list);
    return size;
}
