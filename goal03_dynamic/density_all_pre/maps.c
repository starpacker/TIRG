/* First two Wick insertions. Outer orientation on H is restricted by the early roots.
   Coefficients are raw at input and normalized by sqrt(variance/orbit) at output. */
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
typedef struct {L key;double coeff;} Row;
static const B *sym,*cost;
static const double *inv;
static int ns,batch,nb;
static Row *out;
static int end,capacity;
static int cmp(const void*a,const void*b){
    const Row*p=a,*q=b;
    return (p->key>q->key)-(p->key<q->key);
}
static int power(const B*u,int n,B k){
    int z=0;
    for(int j=0;j<n;j++)z+=u[j]==k;
    return z;
}
static int submit(B*H,int n,const B*root,int nr,int code,int off,double val){
    if(nr){
        int m=power(H,n,*root==61?61:122-*root);
        H[n]=*root;
        if(!submit(H,n+1,root+1,nr-1,code,off+1,val))return 0;
        if(m){
            B V[8];int z=0;
            for(int i=0;i<n;i++)if(i!=z || H[i]+*root!=122)V[z++]=H[i];
            if(z+1!=n)return 0;
            if(!submit(V,z,root+1,nr-1,code+(1<<(off+14)),off+1,val*m*inv[*root]))return 0;
        }
        return 1;
    }
    if(code>=1<<20||n>7||!n)return 0;
    int mass=0;
    for(int j=0;j<n;j++)mass+=cost[H[j]];
    if(mass%nb!=batch)return 1;
    L best=UINT64_MAX;int stab=0;
    for(int p=0;p<ns;p++){
        B X[8];
        for(int i=0;i<n;i++){
            B x=sym[123*p+H[i]];
            int j=i;
            while(j>0 && X[j-1]>x){X[j]=X[j-1];j--;}
            X[j]=x;
        }
        /* Omit the last mode. It is fixed by the other modes and total momentum. */
        L key=0;for(int j=0;j<n-1;j++)key=key*128+X[j]+1;
        if(key<best){best=key;stab=1;}
        else if(key==best)stab++;
    }
    if(!stab||ns%stab||end>=capacity)return 0;
    double p=(double)stab/ns;
    for(int j=0;j<n;j++)p*=inv[H[j]]*(1+power(H,j,H[j]));
    out[end++]=(Row){(best<<20)+code,val*sqrt(p)};
    return 1;
}
API int build(int rows,int n,const B*g,const B*ell,const double*iq,
    const int32_t*sp,const B*left,const double*amt,const B*Q,const double*coef,
    int pass,int batches,int cap,Row*dest){
    if(n<1 || n>8 || rows<=0)return -1;
    sym=g;ns=n;cost=ell;inv=iq;batch=pass;nb=batches;capacity=cap;out=dest;end=0;
    for(int i=0;i<rows;i++){
        const B*w=left+10*i;
        int nr=w[6];
        B H[10];
        if(w[0]>4||nr>2)return -2;
        memcpy(H,w+1,w[0]);
        for(int j=sp[3*i];j<sp[3*i+1];j++){
            const B*z=Q+5*j;
            if(z[0]>3)return -3;
            memcpy(H+w[0],z+1,z[0]);
            if(!submit(H,w[0]+z[0],w+7,nr,sp[3*i+2]+z[4],w[9],amt[i]*coef[j]))return -4;
        }
    }
    qsort(out,end,sizeof(Row),cmp);
    int count=0;
    for(int j=0;j<end;j++){
        if(count && out[count-1].key==out[j].key)out[count-1].coeff+=out[j].coeff;
        else out[count++]=out[j];
    }
    return count;
}
API int compress(int n,const Row*r,int channels,const int32_t*indices,double*gram,int64_t*hist){
    for(int i=0,j;i<n;i=j){
        L u=r[i].key>>20;
        int degree=1;
        for(L v=u;v;v>>=7)degree++;
        hist[degree]++;
        j=i+1;
        while(j<n && r[j].key>>20==u)j++;
        for(int a=i;a<j;a++){
            int k=indices[r[a].key&0xfffff];
            if(k<0||k>=channels)return 1;
            double t=r[a].coeff;
            for(int b=i;b<j;b++){
                int l=indices[r[b].key&0xfffff];
                if(l<0||l>=channels)return 2;
                gram[k*channels+l]+=t*r[b].coeff;
            }
        }
    }
    return 0;
}
