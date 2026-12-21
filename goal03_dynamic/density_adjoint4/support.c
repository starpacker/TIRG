/* Fast support probe, not an interval certificate. */
#include "stream.c"
#define PIV ((1<<16)-1)
typedef uint64_t U;
static U low[PIV+1];
static double R0[PIV+1],g0[PIV+1];
static u8 permutations[48][123];
static int subm[3][70][8],subs[3];
static int find(U h){
    int i=(h*11400714819323198485ULL)>>48;
    while(low[i]&&low[i]!=h)i=(i+1)&PIV;
    return i;
}
static U pack(const u8 *x){U t;memcpy(&t,x,8);return t+1;}
API int config(const u8 *perm,int n,const u8 *keys,const double *r,const double *g){
    memcpy(permutations,perm,sizeof(permutations));
    memset(low,0,sizeof(low));
    for(int i=0;i<n;i++){
        U u=pack(keys+8*i);int j=find(u);
        if(low[j])return -4;
        low[j]=u;
        R0[j]=r[i];g0[j]=g[i];
    }
    for(int d=6;d<=8;d++){
        subsets(d,d==8?4:3,d!=7);
        subs[d-6]=N;
        memcpy(subm[d-6],sub,sizeof(sub));
    }
    return 0;
}
static double orbit(const u8 *h,int n){
    int same=0;
    u8 hit[123]={0};
    for(int a=0;a<n;a++)hit[h[a]]++;
    for(int m=0;m<48;m++){
        u8 *p=permutations[m];
        int j=0;
        while(j<n&&hit[h[j]]==hit[p[h[j]]])j++;
        same+=j==n;
    }
    return 48./same;
}
API int band(int count,const u8 *rows,int plan,const double *alpha,double k,double *rhs,double *st){
    int work=0;
    for(int i=0;i<count;i++){
        const u8 *y=rows+32*i;
        int z=y[0],n=z;
        if(n>8)continue;
        while(n<9&&y[1+n-z])n++;
        if(n>8)continue;
        int64_t ci,entry;
        memcpy(&ci,y+16,8);memcpy(&entry,y+24,8);
        int col=(ci<0?-ci:ci)-1;
        if(col<0||col>=7959)return -1;
        double g=0.,r=0.;
        u8 H[8];memset(H,61,sizeof(H));
        double total=z*2.974;
        for(int j=z;j<n;j++){
            H[j]=y[j-z+1]-1;
            total+=q[H[j]];
        }
        double delta=n?total-144.:2.88;
        if((delta>0)!=(ci<0))return -2;
        if(n<=5){
            U h=pack(y);int p=find(h);
            if(!low[p])return -3;
            g=g0[p];r=R0[p];
        }else{
            if(work!=n){
                work=n;
                N=subs[n-6];
                memcpy(sub,subm[n-6],sizeof(sub));
            }
            int hits;
            double y0=n==6?evaluate6(H,&hits,total):n==7?evaluate7(H,&hits,total):evaluate8(H,&hits,total);
            if(!hits||!y0)continue;
            double b=1.;
            for(int j=0;j<n;j++){
                int t=1;
                for(int m=j-1;m>=0&&H[m]==H[j];m--)t++;
                b/=q[H[j]]*t;
            }
            r=y0*sqrt(b*orbit(H,n));
        }
        double x=entry*(1./1099511627776.)*sqrt(fabs(delta));
        for(int j=0;j<plan;j++){
            double rs=x*(r/(delta+(delta>0?alpha[j]*total:0.))+2*k*g);
            rhs[col*plan+j]+=rs;
        }
        st[n]++;
    }
    return 0;
}
