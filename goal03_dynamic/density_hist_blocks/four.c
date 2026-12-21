#include "../density_hist_gram/outer.c"
static int coord[123];
static int parity(int a,int mask){
    int z=0;
    for(int j=0;j<len4[a];j++)if((mask>>j)&1)z^=coord[lab4[a][j]];
    return z;
}
static void fill4(X*out,int r,int a,int b,Q x){
    int z=parity(a,3);
    assert(z==parity(b,3));
    for(int h=0;h<(1<<len4[a]);h++)for(int k=0;k<(1<<len4[b]);k++){
        int i=len4[a]*3+__builtin_popcount(h);
        int j=len4[b]*3+__builtin_popcount(k);
        int index=((r-4)*81+i*9+j)*512+64*z+8*parity(a,h)+parity(b,k);
        out[index]+=(X)x*x*mass4[a]*mass4[b];
    }
}
void track(const int*keys,X*out){
    memcpy(coord,keys,sizeof(coord));
    for(int a=0;a<7750;a++){
        int p=p4[a];
        for(int l=0;l<size4[p];l++)if(u[a][l])fill4(out,4,a,rr[p][l],u[a][l]);
    }
    for(int a=0;a<124;a++)for(int b=0;b<124;b++)if(vv[a][b])fill4(out,5,a,b,vv[a][b]/5);
    fill4(out,6,0,0,b6/6);
}
