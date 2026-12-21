#include "../density_hist_blocks/block.c"
/* Same-sign P and opposite-sign N kernel lower bounds. */
static Q*P[7][3][8],*N[7][3][8];
static void state(int d,int op){
    int length=7626*64;
    for(int e=0;e*2<=d-2;e++)for(int u=0;u<(e?8:1);u++){
        Q*a=A2[d][e][u],*p=P[d][e][u],*n=N[d][e][u];
        if(!p){
            p=P[d][e][u]=calloc(length,sizeof(Q));n=N[d][e][u]=calloc(length,sizeof(Q));
            assert(p&&n);
        }
        if(op==0)memcpy(n,a,length*sizeof(Q));
        if(op==1)memcpy(p,a,length*sizeof(Q));
        if(op==2)for(int i=0;i<length;i++){
            p[i]+=a[i];assert(p[i]<=n[i]);n[i]-=p[i];
        }
        if(op==3)memset(n,0,length*sizeof(Q));
        if(op==4){free(p);free(n);P[d][e][u]=N[d][e][u]=NULL;}
    }
}
void dispose(void){
    for(int d=2;d<=6;d++)state(d,4);
    done();
}
void low2(int d,int n,const U*h,const uint32_t*abs,const uint32_t*positive,const uint32_t*negative){
    make(d,n,h,abs);
    if(d==6){state(d,1);state(d,3);return;}
    state(d,0);
    make(d,n,h,positive);state(d,1);
    make(d,n,h,negative);state(d,2);
}
void diff2(int g,int cols,const U*DS,const U*ES,const U*back,X*to){
    Q a[128],b[128],c[128],d[128];int n=8*cols;
    assert(n<=128);
    for(int p=0;p<=22000;p++)for(int i=0;i<d2[p];i++)for(int j=0;j<d2[p];j++){
        int x=pairid[p][i],y=pairid[p][j],aa=x*64+j,bb=rot2[x][g]*64+pos2[rot2[y][g]];
        for(int l=0;l<n;l++){
            Q*z=P[DS[l/8]][ES[l/8]][l%8],*w=N[DS[l/8]][ES[l/8]][l%8];
            a[l]=z?z[aa]:0;b[l]=w?w[bb]:0;c[l]=w?w[aa]:0;d[l]=z?z[bb]:0;
        }
        upd(to,a,b,n,tag2[x],m2[x]*m2[y],back);
        upd(to,c,d,n,tag2[x],m2[x]*m2[y],back);
    }
}
