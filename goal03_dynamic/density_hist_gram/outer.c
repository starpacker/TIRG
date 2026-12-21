#include "gram.c"
static U len4[7750],lab4[7750][2],mass4[7750],col4[7750],size4[22001];
static int rr[22001][65],p4[7750];
static Q u[7750][65],vv[124][124],b6;
static int id(const U*h,int n){
    return n==0?0:(n==1?h[0]+1:124+code(h,n));
}
static void row(const U*h,int n){
    int p=M;
    for(int j=0;j<n;j++)p+=mom[h[j]];
    int z=id(h,n),k=size4[p]++;
    assert(z>=0&&z<7750&&k<65);
    p4[z]=p;
    col4[z]=k;
    rr[p][k]=z;
    len4[z]=n;
    mass4[z]=fact(h,n);
    if(n)memcpy(lab4[z],h,n);
}
void prepare4(const int*s,const U*g){
    group=g;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    for(int i=0;i<123;i++)mom[i]=s[i];
    row(NULL,0);
    for(int i=0;i<123;i++){
        U h[2]={i,0};row(h,1);
        for(int j=i;j<123;j++){h[1]=j;row(h,2);}
    }
}
static void fill(int pass,int*off,Term*rows,int degree){
    int masks[15],nm=0;
    for(int m=0;m<(1<<degree);m++)if(__builtin_popcount(m)==4)masks[nm++]=m;
    assert(nm==C[degree][4]);
    Q trace=0;
    for(int i=0;i<n[degree];i++){
        const U*h=H[degree]+degree*i;
        Q z=v[0][degree][i];
        assert(z<(1<<24));
        X w=(X)z*z*fact(h,degree)*nm;
        assert(w<((Q)1<<58)-trace);
        trace+=w;
        for(int m=0;m<nm;m++){
            U free_label[2],t[4];
            int x=0,y=0;
            for(int j=0;j<degree;j++)if((masks[m]>>j)&1)t[x++]=h[j];else free_label[y++]=h[j];
            int l=code(t,4);
            if(pass)rows[--off[l]]=(Term){z,id(free_label,y)};
            else off[l]++;
        }
    }
}
static int take(int i,int k){
    return (len4[i]==1)?0:1+lab4[i][1-k];
}
static void reduce4(X*out){
    memset(vv,0,sizeof(vv));
    for(int a=0;a<7750;a++){
        int p=p4[a];
        for(int l=0;l<size4[p];l++){
            Q x=u[a][l];
            if(!x)continue;
            int b=rr[p][l];
            out[(len4[a]+4)*7+len4[b]+4]+=(X)x*x*mass4[a]*mass4[b];
            for(int h=0;h<len4[a];h++)for(int k=0;k<len4[b];k++){
                if(lab4[a][h]==lab4[b][k])vv[take(a,h)][take(b,k)]+=x;
            }
        }
    }
    b6=0;
    for(int i=0;i<124;i++)for(int j=0;j<124;j++)if(vv[i][j]){
        assert(vv[i][j]%5==0);
        Q z=vv[i][j]/5;
        out[49+(5+len4[i])*7+5+len4[j]]+=(X)z*z;
        if(i==j&&i)b6+=z;
    }
    assert(b6%6==0);
    out[147-1]=(X)(b6/6)*(b6/6);
}
void batch(const int*sizes,const U**labels,const int**values,int count,const U*gs,const U*inv,X*out){
    int N=C[126][4];
    ALLOC(off,N+1,int);
    for(int i=4;i<=6;i++){
        n[i]=sizes[i-4];assert(n[i]>0&&n[i]<2700000);
        H[i]=labels[i-4];v[0][i]=values[i-4];
        fill(0,off,NULL,i);
    }
    for(int i=1;i<=N;i++)off[i]+=off[i-1];
    assert(off[N]>0&&off[N]<44000000);
    ALLOC(records,off[N],Term);
    for(int i=4;i<=6;i++)fill(1,off,records,i);
    for(int step=0;step<count;step++){
        int g=gs[step],ig=inv[step];U pos[7750];
        for(int i=0;i<123;i++)assert(group[123*ig+group[123*g+i]]==i);
        for(int i=0;i<7750;i++){
            U z[2];transform(lab4[i],z,len4[i],ig);
            pos[i]=col4[id(z,len4[i])];
        }
        memset(u,0,sizeof(u));
        int idx=0;
        for(int c=0;c<123;c++)for(int b=0;b<=c;b++)for(int a=0;a<=b;a++)for(int j=0;j<=a;j++,idx++){
            if(off[idx]==off[idx+1])continue;
            U t[4]={j,a,b,c},y[4];
            assert(idx==code(t,4));
            transform(t,y,4,g);
            int w=code(y,4);
            if(off[w]==off[w+1])continue;
            Q m=fact(t,4);
            for(int i=off[idx];i<off[idx+1];i++){
                Q *r=u[records[i].i], v0=m*records[i].v;
                for(int k=off[w];k<off[w+1];k++)r[pos[records[k].i]]+=v0*records[k].v;
            }
        }
        assert(idx==N);
        reduce4(out+step*147);
    }
    free(records);free(off);
}
