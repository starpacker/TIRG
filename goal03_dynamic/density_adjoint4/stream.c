/* Floating prototype: count each high-degree word by its marked decompositions.
   No global table above rank four. Assumes inputs already validated. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
enum {M=123, O=65536};
typedef uint8_t u8;
static double G2[M],G3[M*M],G4[M*M*M],q[M],B3[M*M];
static int idx[2*O],K[M];
static double lin;
static double hist[73],histc[73];
API void histogram(double *y){memcpy(y,hist,sizeof(hist));}
#define POS(i,j) ((i)*M+(j))
#define POS3(i,j,k) (((i)*M+(j))*M+(k))
static inline double v4(int a,int b,int c){return G4[POS3(a,b,c)];}
static int sub[70][8],N;
static void subsets(int n,int d,int skip){
    N=0;
    for(int s=1;s<(1<<n);s++){
        int a=0,b=d;
        if((skip&&(s&1))||__builtin_popcount(s)!=d)continue;
        for(int i=0;i<n;i++)sub[N][(s>>i)&1?a++:b++]=i;
        N++;
    }
}
static void fill4(int a,int b,int c,int d,double f){
    u8 t[]={a,b,c,d};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j)
    for(int k=0;k<4;k++)if(k!=i&&k!=j)
        G4[POS3(t[i],t[j],t[k])]=f;
}
API void init(const int *code,const int *rate,const u8 *low,const double *g,int n,double drift){
    lin=drift;
    for(int i=0;i<2*O;i++)idx[i]=-1;
    for(int i=0;i<M;i++){
        K[i]=code[i];idx[K[i]+O]=i;
        q[i]=rate[i]/500.;
    }
    for(int i=0;i<n;i++){
        const u8 *v=low+i*5;
        switch(v[4]){
        case 2:G2[v[0]]=G2[v[1]]=g[i];break;
        case 3:{
            double s=q[v[0]]+q[v[1]]+q[v[2]];
            double t=q[v[0]]*q[v[0]]+q[v[1]]*q[v[1]]+q[v[2]]*q[v[2]];
            for(int j=0;j<3;j++)for(int k=0;k<3;k++)if(k!=j){
                G3[POS(v[j],v[k])]=g[i];B3[POS(v[j],v[k])]=(s*(s-44.174)-2*t)/50.;
            }
            break;
        }
        case 4:fill4(v[0],v[1],v[2],v[3],g[i]);break;
        }
    }
}
static inline double evaluate6(const u8 *H,int *n,double total){
    double y=0.;int m=0;
    for(int i=1;i<6;i++)for(int j=0;j<i;j++)if(H[i]+H[j]==122){
        u8 out[4];
        for(int l=0,k=0;l<6;l++)if(l!=i&&l!=j)out[k++]=H[l];
        double s=q[H[i]]+q[H[j]];
        y+=lin*s*v4(out[0],out[1],out[2])-(total-s)*G2[H[i]];
        m++;
    }
    for(int s=0;s<N;s++){
        const int *v=sub[s];
        int i=H[v[0]],j=H[v[1]],k=H[v[2]];
        int p=idx[K[i]+K[j]+K[k]+O];
        if(p<0)continue;
        int a=H[v[3]],b=H[v[4]],c=H[v[5]];
        double u=q[i]+q[j]+q[k];
        y-=(u*v4(a,b,c)+(total-u)*v4(i,j,k))/q[p];
        if(p==61)y+=B3[POS(i,j)]*G3[POS(a,b)]+B3[POS(a,b)]*G3[POS(i,j)];
        m+=2;
    }
    *n=m;
    return y;
}
static inline double evaluate7(const u8 *H,int *n,double total){
    double y=0.;int m=0;
    for(int s=0;s<N;s++){
        const int *v=sub[s];
        int i=H[v[0]],j=H[v[1]],k=H[v[2]];
        if(K[i]+K[j]+K[k])continue;
        int a=H[v[3]],b=H[v[4]],c=H[v[5]];
        int ij=POS(i,j);
        double u=q[i]+q[j]+q[k];
        y+=B3[ij]*v4(a,b,c)-(total-u)*G3[ij];
        m++;
    }
    *n=m;
    return y;
}
static inline double evaluate8(const u8 *H,int *n,double total){
    double y=0.;int m=0;
    for(int s=0;s<N;s++){
        const int *v=sub[s];
        int i=H[v[0]],j=H[v[1]],k=H[v[2]],l=H[v[3]];
        if(K[i]+K[j]+K[k]+K[l])continue;
        int a=H[v[4]],b=H[v[5]],c=H[v[6]];
        double u=q[i]+q[j]+q[k]+q[l];
        y-=u*v4(a,b,c)+(total-u)*v4(i,j,k);
        m+=2;
    }
    *n=m;
    return y;
}
API int stream(int d,int left,const u8 *I,int n,const u8 *J,const int *offset,const double *w,const double *z,double *out){
    if(d==6)subsets(6,3,1);else if(d==7)subsets(7,3,0);else if(d==8)subsets(8,4,1);else return -1;
    double mass=0,energy=0,vc=0,ec=0,rows=0,words=0,wc=0;
    memset(hist,0,sizeof(hist));memset(histc,0,sizeof(histc));
    for(int l=0;l<n;l++){
        u8 H[8];memcpy(H,I+left*l,left);
        double sum=0;
        for(int i=0;i<left;i++)sum+=q[H[i]];
        int group=offset[3*l+2];
        for(int r=offset[3*l];r<offset[3*l+1];r++){
            memcpy(H+left,J+(d-left)*r,d-left);
            double total=sum;
            for(int j=left;j<d;j++)total+=q[H[j]];
            int hits=0;
            double y=d==6?evaluate6(H,&hits,total):d==7?evaluate7(H,&hits,total):evaluate8(H,&hits,total);
            if(!hits||!isfinite(y))return -2;
            double a=y*y*w[l]*z[r]/hits;
            int h=(int)((total-2.974*d)/9+.5);
            if(h<0||h>72)return -3;
            double dx=a-histc[h],ss=hist[h]+dx;histc[h]=(ss-hist[h])-dx;hist[h]=ss;
            // Compensated sum for diagnostic output, not directed rounding.
            double U=a-vc,V=mass+U;vc=(V-mass)-U;mass=V;
            U=a/total-ec;V=energy+U;ec=(V-energy)-U;energy=V;
            rows++;
            int mult=1;
            for(int j=left;j<d;j++){
                int t=1;
                for(int a=j-1;a>=left&&H[a]==H[j];a--)t++;
                mult*=t;
            }
            U=group/(double)(mult*hits)-wc;V=words+U;wc=(V-words)-U;words=V;
        }
    }
    out[0]=mass;out[1]=energy;out[2]=rows;out[3]=words;
    return 0;
}
API double sample(const u8 *H,int d){
    int n=0;
    double total=0;
    for(int i=0;i<d;i++)total+=q[H[i]];
    if(d==6){subsets(6,3,1);return evaluate6(H,&n,total);}
    if(d==7){subsets(7,3,0);return evaluate7(H,&n,total);}
    subsets(8,4,1);return evaluate8(H,&n,total);
}
