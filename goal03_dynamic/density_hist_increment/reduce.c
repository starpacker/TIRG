/* Keep a norm bound per side of each of ten 3+3 partitions.
   Normalize every vector by d!, divide by all edge factorials once. */
#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned __int128 U;
typedef uint64_t L;
static L G[7][7][7],N[7][7],a[6][6],r[6][6],factor[]={1,1,2,6,24,120,720};
static int E[6][6],d[6];
static L count;
static U ans[19];
static L triple(int i,int j,int k){
    L s=a[i][j]*N[d[k]][E[i][k]+E[j][k]];
    L t=a[i][k]*N[d[j]][E[i][j]+E[j][k]];
    L v=a[j][k]*N[d[i]][E[i][j]+E[i][k]];
    return s<t?(s<v?s:v):(t<v?t:v);
}
static void price(L denom){
    int w=720,edges=0;
    for(int i=0;i<6;i++){
        edges+=d[i];
        int j=i-1;
        while(j>=0&&d[i]==d[j])j--;
        w/=i-j;
        for(int j1=i+1;j1<6;j1++)
            a[i][j1]=a[j1][i]=G[d[i]][d[j1]][E[i][j1]];
    }
    count+=w;
    U curr=~(U)0;
    for(int t=1;t<6;t++){
        int b[4],l=0;
        for(int u=1;u<6;u++)if(u!=t)b[l++]=u;
        for(int h=1;h<4;h++){
            U x=(U)a[0][t]*a[b[0]][b[h]]*a[b[1+h%3]][b[1+(h+1)%3]]*10000000;
            if(x<curr)curr=x;
        }
        for(int h=t+1;h<6;h++){
            int c[3],q=0;
            for(int u=1;u<6;u++)if(u!=t&&u!=h)c[q++]=u;
            U x=(U)triple(0,t,h)*triple(c[0],c[1],c[2]);
            if(x<curr)curr=x;
        }
    }
    U val=(curr+denom-1)/denom;
    if(val>((U)1<<99))count=UINT64_C(1234567890);
    ans[edges/2]+=val*w;
}
static void visit(int i,int j,L denom) {
    if(i==5) {price(denom);return;}
    int u=(j==5?i+1:i),v=(j==5?i+2:j+1);
    int stop=i?d[i-1]:6;
    for(int k=0;k+d[i]<=stop&&k+d[j]<=stop;k++) {
        if(i==4&&d[i]<d[j])break;
        d[i]+=k;d[j]+=k;E[i][j]=E[j][i]=k;
        visit(u,v,denom*factor[k]);
        d[i]-=k;d[j]-=k;
    }
}
API L run(L *values,L *op,U *out){
    count=0;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++){
        N[i][j]=*op++;
        if(N[i][j]>1000000000LL)return 0;
        for(int k=0;k<7;k++){
            L t=*values++;
            if(t>100000000LL)return 0;
            G[i][j][k]=t;
        }
    }
    for(int i=0;i<19;i++)ans[i]=0;
    visit(0,1,1);
    for(int i=0;i<19;i++)out[i]=ans[i];
    return count;
}
