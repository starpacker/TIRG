#include "rank.c"
typedef struct {I x,e;} Pair;
static U triple[321000][3];
static int th[22001],next[321000],bid[321000];
static void init3(void){
    memset(th,0,sizeof(th));
    for(int i=0;i<123;i++)for(int j=i;j<123;j++)for(int k=j;k<123;k++){
        U w[3]={i,j,k};
        int z=code(w,3);assert(z<321000);
        memcpy(triple[z],w,3);
        int p=M+mom[i]+mom[j]+mom[k];
        assert(p>=0&&p<=22000);
        next[z]=th[p];th[p]=z+1;
    }
    for(int p=0;p<=22000;p++){
        int c=0;
        for(int i=th[p];i;i=next[i-1])bid[i-1]=c++;
        assert(c<1600);
    }
}
static void triples(int r,int u) {
    int d=r+3,N=C[122+r][r];
    ALLOC(mult,N,int); ALLOC(head,22001,int); ALLOC(nxt,N,int);
    ALLOC(off,N+1,int);
    Part *D=NULL;
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n[d];i++){
            const U*h=H[d]+d*i;
            for(int a=0;a<d;a++)for(int b=a+1;b<d;b++)for(int c=b+1;c<d;c++){
                U t[3];int j=0;
                for(int z=0;z<d;z++)if(z!=a&&z!=b&&z!=c)t[j++]=h[z];
                int k=code(t,r);
                if(!mult[k]){
                    int wt=weight(t,r);
                    if(!wt)mult[k]=-1;
                    else{
                        mult[k]=wt*fact(t,r);
                        int p=M+mom[h[a]]+mom[h[b]]+mom[h[c]];
                        nxt[k]=head[p];head[p]=k+1;
                    }
                }
                if(mult[k]<0)continue;
                if(!pass){off[k]++;continue;}
                int idx=--off[k];
                int B=bid[C[h[a]][1]+C[h[b]+1][2]+C[h[c]+2][3]];
                assert(e[u][d][i]<=65535);
                D[idx]=(Part){v[u][d][i],e[u][d][i],B};
            }
        }
        if(!pass){
            for(int i=1;i<=N;i++)off[i]+=off[i-1];
            assert(off[N]<=20000000);
            D=calloc(off[N],sizeof(Part));assert(D);
        }
    }
    assert(!off[0]);
    I steps=0,slots=0;
    for(int p=0;p<=22000;p++)if(head[p]){
        int id[1600],len=0;
        for(int i=th[p];i;i=next[i-1])id[len++]=i-1;
        W diag[1600]={0};
        for(int z=head[p];z;z=nxt[z-1]){
            int k=z-1;
            // Repeated (T,free) number <= choose(d,3).
            for(int l=off[k];l<off[k+1];l++){
                Part a=D[l];assert(a.j<len);
                W x=llabs(a.v)+a.e;
                diag[a.j]+=2*mult[k]*C[d][3]*x*x;
            }
        }
        for(int i=0;i<len;i++)assert(diag[i]<=INT64_MAX);
        ALLOC(G,len*len,Pair);
        for(int z=head[p];z;z=nxt[z-1]){
            int k=z-1;I m=mult[k];
            for(int i=off[k];i<off[k+1];i++){
                Part a=D[i];Pair*q=G+len*a.j;
                I x=2*m*a.v,b=2*m*a.e,ax=llabs(x);
                for(int l=off[k];l<i;l++){
                    Part h=D[l];
                    q[h.j].x+=x*h.v;
                    q[h.j].e+=b*llabs(h.v)+(ax+b)*h.e;
                }
                q[a.j].x+=x*a.v/2;
                q[a.j].e+=(2*ax+b)*a.e/2;
                steps+=i-off[k]+1;
            }
        }
        for(int i=0;i<len;i++)for(int j=0;j<len;j++){
            Pair a=G[i*len+j];
            if(!(a.x||a.e))continue;
            U *x=triple[id[i]],*y=triple[id[j]];
            int k=output(x[0],x[1],x[2],122-y[2],122-y[1],122-y[0]);
            result[u][k].x+=a.x;result[u][k].e+=a.e;
            if(r==3){result[1][k].x+=a.x;result[1][k].e+=a.e;}
            slots++;
        }
        free(G);
    }
    fprintf(stderr,"triples %d %d, %lld steps to %lld slots\n",r,u,(long long)steps,(long long)slots);fflush(stderr);
    free(D);free(off);free(mult);free(head);free(nxt);
}
int rank6(const int*counts,const U**words,const int**Vs,const int**Es,Cell*out){
    init3();
    result[0]=out;result[1]=out+norb;
    for(int i=0;i<=6;i++){
        n[i]=counts[i];H[i]=words[i];assert(n[i]>0&&n[i]<2700000);
        for(int j=0;j<2;j++){
            v[j][i]=Vs[7*j+i];e[j][i]=Es[7*j+i];
            for(int t=0;t<n[i];t++){
                assert(abs(v[j][i][t])<500000000&&e[j][i][t]>=0&&e[j][i][t]<1000000);
                if(i==6&&j)assert(v[0][i][t]==v[1][i][t]&&e[0][i][t]==e[1][i][t]);
            }
        }
        int covered=0;
        for(int j=0;j<n[i];j++){
            const U*h=H[i]+i*j;
            if(j)assert(memcmp(h-i,h,i)<0);
            int p=0;
            for(int y=0;y<i;y++){assert(h[y]<123);p+=mom[h[y]];}
            assert(p==0);
            int wt=weight(h,i);
            if(!wt)continue;
            covered+=wt;
            for(int g=1;g<4;g++){
                U tmp[6];transform(h,tmp,i,g);
                int k=lookup_h(i,tmp);assert(k>=0);
                for(int l=0;l<2;l++)assert(v[l][i][k]==v[l][i][j]&&e[l][i][k]==e[l][i][j]);
            }
        }
        assert(covered==n[i]);
    }
    for(int j=0;j<=2;j++)for(int r=0;r<=j;r++)small(j,r);
    for(int r=0;r<=3;r++)for(int j=0;j<2-(r==3);j++)triples(r,j);
    return 0;
}
