#include <stdint.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned __int128 U;
typedef uint64_t L;
static L G[7][7][7],E[6][6],factor[]={1,1,2,6,24,120,720};
static int d[6];
static L count;
static U ans[19];
static void visit(int i,int j,L denom) {
    if(i==5) {
        L a[6][6];
        count++;
        for(int p=0;p<6;p++)for(int q=p+1;q<6;q++)
            a[p][q]=a[q][p]=G[d[p]][d[q]][E[p][q]];
        U curr=~(U)0;
        for(int t=1;t<6;t++){
            int b[4],l=0;
            for(int u=1;u<6;u++)if(u!=t)b[l++]=u;
            for(int h=1;h<4;h++){
                U x=(U)a[0][t]*a[b[0]][b[h]]*a[b[1+h%3]][b[1+(h+1)%3]];
                if(x<curr)curr=x;
            }
        }
        ans[denom?((d[0]+d[1]+d[2]+d[3]+d[4]+d[5])/2):0]+=(curr+denom-1)/denom;
        return;
    }
    int u=(j==5?i+1:i),v=(j==5?i+2:j+1);
    for(int k=0;k+d[i]<=6&&k+d[j]<=6;k++) {
        d[i]+=k;d[j]+=k;E[i][j]=k;
        visit(u,v,denom*factor[k]);
        d[i]-=k;d[j]-=k;
    }
}
API L run(L *values,U *out){
    count=0;
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++){
        L t=*values++;
        if(t>10000000000LL)return 0;
        G[i][j][k]=t;
    }
    for(int i=0;i<19;i++)ans[i]=0;
    visit(0,1,1);
    for(int i=0;i<19;i++)out[i]=ans[i];
    return count;
}
