#include "../density_hist_gram/gram.c"
/* Nonnegative Gram slices indexed by the parity vector of an unmatched block. */
static Q A0[7][4][8], A1[7][3][8][123], *A2[7][3][8];
static int tag[123],tag2[7626];
static inline int pick(const U*h,int len,int mask){
    int b=0;
    for(int j=0;j<len;j++)if(mask&(1<<j))b^=tag[h[j]];
    return b;
}
static inline int addfree(const U*a,int k,int*E,int*U0){
    int len=0;
    for(int m=0;m<(1<<k);m++){
        int z=__builtin_popcount(m);
        if(2*z>k)continue;
        E[len]=z;U0[len++]=pick(a,k,m);
    }
    return len;
}
void init(const int*s,const U*g,const int*tags){
    group=g;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    for(int i=0;i<123;i++){
        mom[i]=s[i];tag[i]=tags[i];
        for(int j=i;j<123;j++){
            U a[2]={i,j};int q=code(a,2),p=M+s[i]+s[j];
            m2[q]=fact(a,2);pos2[q]=d2[p]++;pairid[p][pos2[q]]=q;pc2[q]=p;tag2[q]=tags[i]^tags[j];
            for(int t=0;t<48;t++){U y[2];transform(a,y,2,t);rot2[q][t]=code(y,2);}
        }
    }
    for(int d=2;d<=6;d++)for(int e=0;e*2<=d-2;e++)for(int u=0;u<(e?8:1);u++){
        A2[d][e][u]=calloc(7626*64,sizeof(Q));assert(A2[d][e][u]);
    }
}
void done(void){
    for(int d=2;d<=6;d++)for(int e=0;e*2<=d-2;e++)for(int u=0;u<(e?8:1);u++)free(A2[d][e][u]);
}
void make(int d,int n,const U*h,const uint32_t*v){
    int k=d-2,N=C[122+k][k];
    ALLOC(off,N+1,int);
    ALLOC(mult,N,U);
    memset(A0[d],0,sizeof A0[d]);
    memset(A1[d],0,sizeof A1[d]);
    for(int e=0;e*2<=d-2;e++)for(int u=0;u<(e?8:1);u++)memset(A2[d][e][u],0,7626*64*sizeof(Q));
    assert(n>0&&n<2700000&&d>=2&&d<=6);
    int masks[15],nm=0;
    for(int m=0;m<(1<<d);m++)if(__builtin_popcount(m)==2)masks[nm++]=m;
    Q tr=0;
    Term *rows=NULL;
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n;i++){
            const U*w=h+i*d;
            if(!pass){
                X z=(X)v[i]*v[i]*fact(w,d);assert(z<((Q)1<<55)-tr);tr+=z;
                int E[64],U0[64],len=addfree(w,d,E,U0);
                for(int a=0;a<len;a++)A0[d][E[a]][U0[a]]+=z;
                for(int p=0;p<d;p++){
                    U rem[5];int j=0;
                    for(int q=0;q<d;q++)if(p!=q)rem[j++]=w[q];
                    len=addfree(rem,d-1,E,U0);
                    for(int a=0;a<len;a++)A1[d][E[a]][U0[a]][w[p]]+=z;
                }
            }
            for(int j=0;j<nm;j++){
                U a[4],b[2];int x=0,y=0;
                for(int l=0;l<d;l++)if((masks[j]>>l)&1)b[x++]=w[l];else a[y++]=w[l];
                int t=code(a,k);
                if(!pass){
                    off[t]++;
                    if(!mult[t])mult[t]=fact(a,k);
                }else rows[--off[t]]=(Term){v[i],code(b,2)};
            }
        }
        if(!pass){
            for(int i=1;i<=N;i++)off[i]+=off[i-1];
            assert(off[N]<=40500000);
            rows=calloc(off[N],sizeof(Term));assert(rows);
        }
    }
    for(int t=0;t<N;t++)if(mult[t]){
        int y=t,m=122+k;U word[4];
        for(int j=k;j>0;j--){
            while(C[m][j]>y)m--;
            y-=C[m][j];word[j-1]=m-j+1;m--;
        }
        assert(y==0&&code(word,k)==t);
        int E[16],U0[16],len=addfree(word,k,E,U0);
        Q *base[16];int cnt[16],nn=0;
        for(int l=0;l<len;l++){
            Q *ptr=A2[d][E[l]][U0[l]];int q=0;
            while(q<nn&&base[q]!=ptr)q++;
            if(q==nn){base[nn]=ptr;cnt[nn++]=0;}
            cnt[q]+=mult[t];
        }
        for(int a=off[t];a<off[t+1];a++){
            int z=rows[a].i*64;
            for(int j=0;j<nn;j++){
                Q *r=base[j]+z,w=(Q)cnt[j]*rows[a].v;
                for(int b=off[t];b<off[t+1];b++)r[pos2[rows[b].i]]+=w*rows[b].v;
            }
        }
    }
    free(off);free(rows);free(mult);
}
static void upd(X*to,const Q*a,const Q*b,int n,int s,int m, const U*back){
    for(int i=0;i<n;i++)if(a[i]){
        X z=(X)m*a[i];
        int j=(i/8)*n/8;
        int u=i%8;
        for(int l=0;l<n;l++)if(b[l])
            to[(j+l/8)*512+s*64+u*8+back[l%8]]+=z*b[l];
    }
}
void table2(int g,int r,int cols,const U*DS,const U*ES,const U*back,X*to){
    Q a[128],b[128];int n=8*cols;
    assert(n<=128&&r>=0&&r<=2);
    if(r<=1){
        for(int i=0;i<(r?123:1);i++){
            for(int j=0;j<n;j++){
                int d=DS[j/8],e=ES[j/8],u=j%8;
                a[j]=r?A1[d][e][u][i]:A0[d][e][u];
                b[j]=r?A1[d][e][u][group[123*g+i]]:A0[d][e][u];
            }
            upd(to,a,b,n,r?tag[i]:0,1,back);
        }
    }else{
        for(int p=0;p<=22000;p++)for(int i=0;i<d2[p];i++)for(int j=0;j<d2[p];j++){
            int x=pairid[p][i],y=pairid[p][j],aa=x*64+j,bb=rot2[x][g]*64+pos2[rot2[y][g]];
            for(int l=0;l<n;l++){
                Q*z=A2[DS[l/8]][ES[l/8]][l%8];
                a[l]=z?z[aa]:0;b[l]=z?z[bb]:0;
            }
            upd(to,a,b,n,tag2[x],m2[x]*m2[y],back);
        }
    }
}
