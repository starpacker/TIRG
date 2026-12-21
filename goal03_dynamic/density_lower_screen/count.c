/* Raw histories, with labelled parent choices but unordered drift outputs. */
#include <stdint.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef struct {B d,u[3],z; int r; double s;} vertex;
static vertex split[123][1600];
static int n[123],last[123][4];
static double price[123][4],inv[123];
static int index3(int a,int b,int c){
    return 169*(a+6)+13*(b+6)+(c+6);
}
API int setup(const int *v) {
    int g[13*13*13];
    memset(g,255,sizeof(g));
    int K[123];
    for(int i=0;i<123;i++){
        g[index3(v[3*i],v[3*i+1],v[3*i+2])]=i;
        int q=0;for(int l=0;l<3;l++)q+=v[3*i+l]*v[3*i+l];
        K[i]=q;inv[i]=1/(2.974+9*q);
    }
    int nt=0;
    for(int d=0;d<=3;d++)for(int i=0;i<(d>=1?123:1);i++)
    for(int j=i*(d>=2);j<(d>=2?123:1);j++)
    for(int k=j*(d>=3);k<(d>=3?123:1);k++){
        int r[3]={0};int e=0;
        B word[3]={i,j,k};double f=1.;int z=0;
        for(int a=0;a<d;a++){
            int x=word[a];for(int l=0;l<3;l++)r[l]+=v[3*x+l];
            e+=K[x];f*=inv[x];z+=x==61;
        }
        if(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]>9)continue;
        int p=g[index3(r[0],r[1],r[2])];
        if(p<0 ||n[p]>=1600)return -1;
        double b=.824;
        double c=d==0?-b-b*b*b/6:d==1?1.974-b*b/2:d==2?
            (-.412+.09*(K[i]+K[j]-K[p]))*(1+(i!=j)):
            (i==k?-1./6:(i==j||j==k)?-.5:-1.);
        if(c==0)return -2;
        vertex t={d,{i,j,k},z,9000*(e-K[p])+2974*(d-1),c*c*f};
        split[p][n[p]++]=t;
        last[p][z]++;price[p][z]+=t.s;nt++;
    }
    return nt;
}
typedef struct {uint64_t num[7];double mass[7];} Row;
static Row *out;
static int errs=0;
static int trace;
static void step(int ev,const B *a,int len,int left,const B* plan,int r0,int r1,double w) {
    B b[12];memcpy(b,a,len);
    for(int j=0;j<plan[1];j++)b[len++]=plan[j+2];
    int ins=plan[0];
    if(ev==0){
        int z=0;for(int j=0;j<len;j++)z+=b[j]==61;
        if(!ins||len>7||z>4){errs=1;return;}
        int dst=0;
        if(trace){
            /* The arity correction is one of -2974,0,2974,5948. */
            int x=(r0%9000+9000)%9000;
            int y=(r1%9000+9000)%9000;
            if(x==6026)x=-2974;if(y==6026)y=-2974;
            int l=(r0-x)/9000+10+38*(x/2974+1);
            int q=(r1-y)/9000+10+38*(y/2974+1);
            if(l<0||l>=152||q<0||q>=152){errs=2;return;}
            dst=l*152+q;
        }
        Row*q=out+dst;
        double v=w;for(int j=0;j<len;j++)v*=inv[b[j]];
        for(int j=0;j<len;j++){
            int x=b[j],k=z-(x==61);double m=v/inv[x];
            for(int u=0;u<4;u++)if(last[x][u]){
                q->num[k+u]+=last[x][u];q->mass[k+u]+=m*price[x][u];
            }
        }
        return;
    }
    B h[12];
    if(!ins){
        for(int i=0;i<len;i++)for(int j=0;j<i;j++)if(b[i]+b[j]==122){
            int l=0;for(int k=0;k<len;k++)if(i!=k && j!=k)h[l++]=b[k];
            step(ev-1,h,l,left,plan+5,r0,r1,w*4);
        }
    }else{
        for(int i=0;i<len;i++){
            int x=b[i],l=0;
            for(int k=0;k<len;k++)if(k!=i)h[l++]=b[k];
            for(const vertex*t=split[x];t<split[x]+n[x];t++){
                for(int q=0;q<t->d;q++)h[l+q]=t->u[q];
                step(ev-1,h,l+t->d,left-1,plan+5,left==2?t->r:r0,left==1?t->r:r1,
                   w*t->s/(t->d>0?inv[t->u[0]]:1)/(t->d>1?inv[t->u[1]]:1)/(t->d>2?inv[t->u[2]]:1));
            }
        }
    }
}
API int measure(int n,const B *plan,Row*rows) {
    trace=n==2;out=rows;errs=0;
    B empty[1]={0};
    step(n,empty,0,2,plan,0,0,1);
    return errs;
}
