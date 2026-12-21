#include "../density_hist_six/rank.c"
/* K2 is stored explicitly. K3 is stored after averaging over the common rotation
   of its two labels and matrix transposition. */
typedef uint64_t Q;
typedef __uint128_t X;
typedef struct __attribute__((packed)) {uint32_t v;uint16_t i;} Term;
static int N2,N3,nt,head3[22001],next3[321000],pos3[321000],begin[321000],dim[22001];
static int rots[321000][48],mn[321000],rot2[7626][48],pos2[7626],pairid[22001][64],d2[22001];
static U ties[321000][49],m3[321000],m2[7626];
static int pc2[7626],pc3[321000];
static int16_t *s3;
static Q *G3[7];
static Q G2[7][7626][64];
int prepare(const int*s,const U*g){
    group=g;
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    N2=C[124][2];N3=C[125][3];
    for(int i=0;i<123;i++){
        mom[i]=s[i];
        for(int j=i;j<123;j++){
            U a[2]={i,j};int z=code(a,2);
            int p=M+s[i]+s[j];
            m2[z]=fact(a,2);pos2[z]=d2[p]++;pairid[p][pos2[z]]=z;pc2[z]=p;
            for(int t=0;t<48;t++){U y[2];transform(a,y,2,t);rot2[z][t]=code(y,2);}
            for(int k=j;k<123;k++){
                U w[3]={i,j,k};
                int b=code(w,3),q=p+s[k];
                next3[b]=head3[q];head3[q]=b+1;
                pc3[b]=q;m3[b]=fact(w,3);
                int low=N3;
                for(int t=0;t<48;t++){
                    U y[3];transform(w,y,3,t);
                    int l=rots[b][t]=code(y,3);
                    if(l<low){ties[b][0]=0;low=l;}
                    if(l==low)ties[b][++ties[b][0]]=t;
                }
                mn[b]=low;
            }
        }
    }
    for(int p=0;p<=22000;p++)for(int i=head3[p];i;i=next3[i-1]){
        pos3[i-1]=dim[p]++;
        assert(dim[p]<1600);
    }
    nt=0;
    for(int i=0;i<N3;i++)if(mn[i]==i){
        begin[i]=nt;nt+=dim[pc3[i]];
    }
    s3=calloc(nt,sizeof(int16_t));assert(s3&&nt<5000000);
    for(int d=3;d<=6;d++){
        G3[d]=calloc(nt,sizeof(Q));assert(G3[d]);
    }
    return nt;
}
static inline void select_min(int i,int j,int*b,int*h){
    for(int k=1;k<=ties[i][0];k++){
        int l=rots[j][ties[i][k]];
        if(l<*b){*b=l;*h=1;}
        else if(l==*b)(*h)++;
    }
}
static inline void merge(int d,int i,int j,Q x){
    int a=mn[i]<mn[j]?mn[i]:mn[j],b=N3,h=0;
    if(a==mn[i])select_min(i,j,&b,&h);
    if(a==mn[j])select_min(j,i,&b,&h);
    assert(h>0&&96%h==0&&pc3[a]==pc3[b]);
    int t=begin[a]+pos3[b];
    assert(!s3[t]||s3[t]==h*m3[a]*m3[b]);
    s3[t]=h*m3[a]*m3[b];
    assert(G3[d][t]<=UINT64_MAX-x);
    G3[d][t]+=x;
}
static void calc(int d,int r,int n,const U*H,const uint32_t*V){
    int k=d-r,N=C[122+k][k];
    ALLOC(off,N+1,int);ALLOC(mult,N,U);
    ALLOC(nxt,N,int);ALLOC(head,22001,int);
    int masks[20],nm=0;
    for(int l=0;l<(1<<d);l++)if(__builtin_popcount(l)==r)masks[nm++]=l;
    assert(nm==C[d][r]);
    Q tr=0;
    Term*T=NULL;
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n;i++){
            const U*h=H+i*d;
            if(!pass){
                X y=(X)V[i]*V[i]*fact(h,d)*nm;
                assert(y<INT64_MAX-tr);
                tr+=y;
            }
            for(int t=0;t<nm;t++){
                U a[4],b[3];int x=0,y=0;
                for(int j=0;j<d;j++)if((masks[t]>>j)&1)b[x++]=h[j];else a[y++]=h[j];
                int l=code(a,k);
                if(!mult[l]){
                    int f=r==2?1:weight(a,k);
                    if(!f)mult[l]=255;
                    else{
                        int p=M;
                        for(int j=0;j<r;j++)p+=mom[b[j]];
                        mult[l]=f*fact(a,k);
                        nxt[l]=head[p];head[p]=l+1;
                    }
                }
                if(mult[l]==255)continue;
                if(!pass)off[l]++;
                else{
                    int q=code(b,r);if(r==3)q=pos3[q];
                    T[--off[l]]=(Term){V[i],q};
                }
            }
        }
        if(!pass){
            for(int i=1;i<=N;i++)off[i]+=off[i-1];
            assert(off[N]<=40000000);
            T=calloc(off[N],sizeof(Term));assert(T);
        }
    }
    Q diag=0;
    for(int p=0;p<=22000;p++)if(head[p]){
        if(r==2){
            for(int j=head[p];j;j=nxt[j-1]){
                int k0=j-1;
                for(int h=off[k0];h<off[k0+1];h++){
                    Q*row=G2[d][T[h].i];
                    Q z=(Q)mult[k0]*T[h].v;
                    for(int l=off[k0];l<off[k0+1];l++)row[pos2[T[l].i]]+=z*T[l].v;
                }
            }
            for(int i=0;i<d2[p];i++){
                int z=pairid[p][i];diag+=m2[z]*G2[d][z][i];
            }
        }else{
            int names[1600],len=dim[p];
            for(int i=head3[p];i;i=next3[i-1])names[pos3[i-1]]=i-1;
            ALLOC(G,len*len,Q);
            for(int j=head[p];j;j=nxt[j-1]){
                int k0=j-1;
                for(int h=off[k0];h<off[k0+1];h++){
                    Q*row=G+T[h].i*len;
                    Q z=(Q)mult[k0]*T[h].v;
                    for(int l=off[k0];l<h;l++)row[T[l].i]+=2*z*T[l].v;
                    row[T[h].i]+=z*T[h].v;
                }
            }
            for(int i=0;i<len;i++)for(int j=0;j<len;j++){
                Q t=G[i*len+j];
                if(t){
                    if(i==j)diag+=m3[names[i]]*t;
                    merge(d,names[i],names[j],t);
                }
            }
            free(G);
        }
    }
    assert(diag==tr);
    free(T);free(mult);free(off);free(head);free(nxt);
}
static int findword(const U*h,int n,int d,const U*y){
    int l=0,r=n;
    while(l<r){
        int t=(l+r)/2;
        int v=memcmp(h+t*d,y,d);
        if(!v)return t;
        if(v<0)l=t+1;else r=t;
    }
    return -1;
}
int update(int d,int n,const U*h,const uint32_t*v){
    assert(d>=2&&d<=6&&n>0&&n<2700000);
    int total=0;
    for(int i=0;i<n;i++){
        const U*w=h+d*i;
        int p=0;
        for(int j=0;j<d;j++){assert(w[j]<123&&(!j||w[j]>=w[j-1]));p+=mom[w[j]];}
        assert(p==0&&(!i||memcmp(w-d,w,d)<0));
        int wt=weight(w,d);if(!wt)continue;
        total+=wt;
        for(int l=0;l<4;l++){
            U y[6];transform(w,y,d,l);
            int t=findword(h,n,d,y);assert(t>=0&&v[i]==v[t]);
        }
    }
    assert(n==total);
    memset(G2[d],0,sizeof(G2[d]));
    if(d>=3)memset(G3[d],0,sizeof(Q)*nt);
    calc(d,2,n,h,v);
    if(d>=3)calc(d,3,n,h,v);
    return 0;
}
int output_table(X*cross,X*self,X*pooled){
    for(int p=0;p<=22000;p++)for(int i=0;i<d2[p];i++)for(int j=0;j<d2[p];j++){
        int ii=pairid[p][i],jj=pairid[p][j];
        for(int a=2;a<=6;a++){
            X x=(X)m2[ii]*m2[jj]*G2[a][ii][j];
            if(!x)continue;
            self[a*22001+p]+=x*G2[a][ii][j];
            for(int g=0;g<48;g++){
                int u=rot2[ii][g],v=pos2[rot2[jj][g]];
                for(int b=2;b<=6;b++)cross[(g*7+a)*7+b]+=x*G2[b][u][v];
            }
        }
    }
    for(int i=0;i<nt;i++)if(s3[i]){
        for(int a=3;a<=6;a++){
            X x=(X)s3[i]*G3[a][i];
            if(!x)continue;
            for(int b=3;b<=6;b++){
                X z;
                assert(!__builtin_mul_overflow(x,(X)G3[b][i],&z));
                assert(!__builtin_add_overflow(pooled[a*7+b],z,pooled+a*7+b));
            }
        }
    }
    return 0;
}
void release(void){
    free(s3);for(int a=3;a<=6;a++)free(G3[a]);
}
