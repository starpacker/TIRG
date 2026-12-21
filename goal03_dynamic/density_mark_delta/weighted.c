/* Direct signed Wick maps on the stabilizer of the tagged early momenta.
   Ordering: 0..122, zero 61, all input and output groups normalized. */
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef uint64_t L;
typedef struct { L key; double v; int src; B a,c,n,d; } Link;
static int cmp(const void*aa,const void*bb){
    const Link*a=aa,*b=bb;
    return (a->key>b->key)-(a->key<b->key);
}
static int freq(const B*x,int n,B v){
    int h=0;
    for(int i=0;i<n;i++) h+=x[i]==v;
    return h;
}
static L canonical(const B*x,int n,const B*g,int s,int *orbit){
    L ca=UINT64_MAX;
    int count=0;
    for(int i=0;i<s;i++,g+=123){
        B u[8];
        for(int j=0;j<n;j++){
            B v=g[x[j]]+1;
            int b=j;
            while(b && u[b-1]>v){u[b]=u[b-1];b--;}
            u[b]=v;
        }
        L t=0;for(int j=0;j<n;j++)t=(t<<7)|u[j];
        if(t<ca){ca=t;count=1;}
        else if(t==ca)count++;
    }
    *orbit=s/count;
    return ca;
}
static int fac(int n,int k){
    int v=1;while(k--)v*=n--;return v;
}
API int run(int len,int times,int s,const B*sym,const B*rest,const B*pars,const double*values,
          const int32_t*span,const double*coef,const double*yn,double*out,int threshold,int *stats, const B *ell,const B *root,double*diag){
    if(threshold!=3)return 7;
    int count=0;
    for(int j=0;j<len;j++)count+=span[j*3+2]-span[j*3+1];
    if(count<1 || count>24000000|| times>15 || s>8)return 1;
    int batches=(count/1350000)|1,maxnum=5200000;
    Link*Q=malloc(sizeof(Link)*maxnum);
    if(!Q)return 2;
    for(int pass=0;pass<batches;pass++){
    int m=0;
    for(int j=0;j<len;j++){
        int src=span[3*j],y0=span[3*j+1],y1=span[3*j+2];
        int n=rest[6*j];B x[8];
        if(n>5){free(Q);return 3;}
        memcpy(x,rest+6*j+1,n);
        int mass=0;for(int b=0;b<n;b++)mass+=ell[x[b]];
        for(int t=y0;t<y1;t++){
            const B*p=pars+6*t;
            int d=p[2],f=(d>threshold),b=n,orb;
            int rate=mass;
            for(int l=0;l<d;l++)rate+=ell[p[3+l]];
            if(rate%batches!=pass)continue;
            if(m==maxnum){free(Q);return 8;}
            double w=values[t]*coef[j];
            if(!f) {
                for(int a=0;a<d;a++){w*=sqrt(1+freq(x,b,p[a+3]));x[b++]=p[a+3];}
            }
            else w*=sqrt(fac(n+d,d));
            L k=canonical(x,b,sym,s,&orb)|((L)(f?d:0)<<60);
            Q[m++]=(Link){k,w/sqrt(orb),src,p[0],p[1],n+d,(f?d:1)};
        }
    }

    qsort(Q,m,sizeof(Link),cmp);
    double v[8*150];
    int d0=times*10;
    int blocks=0;
    for(int j=0,h;j<m;j=h){
        int n=Q[j].n,d=Q[j].d;
        B used[8]={0};
        for(h=j;h<m && Q[h].key==Q[j].key;h++){
            const Link*r=Q+h;
            if(r->n!=n||r->d!=d){free(Q);return 5;}
            for(int p=0;p<3;p++){
                int l=2*p-r->a+r->c;
                if(2*p<r->a)continue;
                if(l>7){free(Q);return 6;}
                double a=yn[(r->a*4+r->c)*3+p]*r->v;
                double*dest=v+l*d0;
                const double*src=coef+len+(3*r->src+p)*d0;
                if(used[l]) for(int i=0;i<d0;i++)dest[i]+=a*src[i];
                else for(int i=0;i<d0;i++)dest[i]=a*src[i];
                used[l]=1;
            }
        }
        blocks++;
        /* Each bit mask chooses which earliest slots to multiply at the terminal.
           Within each subset the second mask selects creation vs annihilation. */
        int ne=root[0];
        for(int take=1;take<(1<<ne);take++){
            for(int down=take;;down=(down-1)&take){
                double z=1.; int end=n;
                for(int b=0;b<ne;b++)if(take&(1<<b)){
                    int neg=(down>>b)&1;int p=root[1+b];
                    int idx=neg?122-p:p;
                    L key=Q[j].key;
                    int power=0;
                    while(key){power+=((int)(key&127)==idx+1);key>>=7;}
                    if(b==1 && root[1]==p && (take&1) && neg==(down&1))power+=neg?-1:1;
                    z*=neg?power:(1+power);
                    end+=neg?-1:1;
                }
                if(z>0){
                    double*dst=diag+((take*4+down)*11+end)*d0;
                    for(int a=0;a<8;a++)if(used[a]){
                        for(int i=0;i<d0;i++)dst[i]+=z*v[a*d0+i]*v[a*d0+i];
                    }
                }
                if(down==0)break;
            }
        }
        for(int a=0;a<8;a++)if(used[a])for(int b=0;b<=a;b++)if(used[b]){
            double*dest=out+((((d-1)*9+n)*8+a)*8+b)*d0;
            for(int i=0;i<d0;i++)dest[i]+=v[a*d0+i]*v[b*d0+i];
        }
    }
    stats[0]+=m;stats[1]+=blocks;
    }
    free(Q);return stats[0]==count?0:4;
}
