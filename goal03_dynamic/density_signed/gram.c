/* Signed overlap. See density_signed_check for an external roundoff budget. */
#include "../density_oct/basis.c"
#include <math.h>
typedef struct{U tag;double value;} Item;
static int shells[123];
static double variance[123],fac[10];
static inline int leg(int code){
    if(code<-OFFSET || code>OFFSET)return -1;
    return look[OFFSET+code];
}
static inline double pair(int x,int power){
    return .09*(power-shells[x])-.412;
}
static void prepare(void){
    for(int i=0;i<123;i++){variance[i]=500./s[i];shells[i]=(s[i]-1487)/4500;}
    fac[0]=1;
    for(int j=1;j<=9;j++)fac[j]=fac[j-1]*j;
}
static Item *list;
static size_t limit,used;
typedef struct{FILE*f;Item *data;int pos;size_t length;} Segment;
static Segment part[256];
static int buckets;
static inline int flush_segment(Segment*q){
    REQUIRE(fwrite(q->data,sizeof(Item),q->pos,q->f)==(size_t)q->pos);
    q->length+=q->pos;q->pos=0;
    return 0;
}
static inline int post(const byte*h,int n,int f,int mask,double scale){
    byte a[8],r[8];int u=0,v=0;
    for(int i=0;i<n;i++){
        if((mask>>i)&1){
            if(i && h[i]==h[i-1] && !((mask>>(i-1))&1))return 0;
            r[v++]=h[i];
        }else a[u++]=h[i];
    }
    int idx=0;U key=~(U)0;
    int m=123;U axes=0;
    for(int i=0;i<f;i++){
        int j=a[i];if(first[j]<m){m=first[j];axes=0;}
        if(first[j]==m)axes|=move[j];
    }
    while(axes){
        int j=__builtin_ctzll(axes);axes&=axes-1;
        byte t[8];
        for(int k=0;k<f;k++){
            byte x=action[j][a[k]];int l=k;
            while(l && t[l-1]>x){t[l]=t[l-1];l--;}t[l]=x;
        }
        U y=pack(t,f);
        if(y<key){key=y;idx=j;}
    }
    int ell=0;
    for(int k=0,t=1;k<v;k++){
        if(k && r[k]==r[k-1])t++;else t=1;
        ell+=shells[r[k]];scale*=variance[r[k]]/t;
    }
    for(int k=0;k<v;){
        int l=k+1;while(l<v && r[l]==r[k])l++;
        int x=r[k];REQUIRE(used<limit && ell-shells[x]<=31);
        Item record={(key<<13)|((U)(n-7)<<12)|((U)action[idx][x]<<5)|(ell-shells[x]),
                            scale*(l-k)/variance[x]};
        if(buckets){
            U index=(key*11400714819323198485ULL)>>56;
            Segment*q=part+(index&(buckets-1));
            q->data[q->pos++]=record;
            if(q->pos==8192)REQUIRE(!flush_segment(q));
        }else list[used]=record;
        used++;
        k=l;
    }
    return 0;
}
static int collect(const byte*src,int count,int n,int f){
    int patterns[256],len=0;
    for(int m=1;m<(1<<n);m++)if(__builtin_popcount(m)==n-f)patterns[len++]=m;
    for(int i=0;i<count;i++){
        const byte*h=src+i*16;
        double scale;memcpy(&scale,h+8,8);
        for(int j=0,t=1;j<n;j++){
            REQUIRE(h[j]<123 && (!j || h[j]>=h[j-1]));
            if(j && h[j-1]==h[j])t++;else t=1;
            scale*=t;
        }
        for(int j=0;j<len;j++)REQUIRE(!post(h,n,f,patterns[j],scale));
    }
    return 0;
}
static int radix(void){
    Item*tmp=malloc(used*sizeof(Item));REQUIRE(tmp);
    for(int bit=0;bit<64;bit+=11){
        size_t hist[2048]={0};
        for(size_t i=0;i<used;i++)hist[(list[i].tag>>bit)&2047]++;
        size_t off=0;
        for(int j=0;j<2048;j++){size_t t=hist[j];hist[j]=off;off+=t;}
        for(size_t i=0;i<used;i++)tmp[hist[(list[i].tag>>bit)&2047]++]=list[i];
        Item *swap=tmp;tmp=list;list=swap;
    }
    free(tmp);return 0;
}
static int stabilizer(U key,int f,int *g,int *p,int *j,double*factor){
    byte h[8];*p=*j=0;*factor=1;
    for(int i=f-1;i>=0;i--){h[i]=key&127;key>>=7;}
    for(int i=0,t=1;i<f;i++){
        if(i && h[i-1]==h[i])t++;else t=1;
        *factor*=variance[h[i]]/t;
        *p+=w[h[i]];*j+=shells[h[i]];
    }
    int size=0;
    for(int r=0;r<48;r++){
        int ok=1;
        for(int i=0;i<f;){
            int v=action[r][h[i]];
            int z=i+1;while(z<f && h[i]==h[z])z++;
            int cnt=0;
            for(int t=0;t<f;t++)cnt+=(h[t]==v);
            if(cnt!=z-i){ok=0;break;}
            i=z;
        }
        if(ok)g[size++]=r;
    }
    return size;
}
/* Kernel for >=2 shared legs. Values indexed by number of legs, sum, exterior rate. */
static double kernel[5][1301][94];
static int pmap[SIZE];
#ifdef HISTOGRAM
typedef struct{double t[28];int count,idx[28];} Row;
static Row shape2[4][830],shape3[123];
static double bins[4][91];
static void compact(Row*q){
    q->count=0;
    for(int j=0;j<28;j++)if(q->t[j])q->idx[q->count++]=j;
}
API int readbins(double*z){
    memcpy(z,bins,sizeof(bins));return 0;
}
#endif
static int kernels(void){
#ifdef HISTOGRAM
    memset(shape2,0,sizeof(shape2));memset(shape3,0,sizeof(shape3));
    memset(bins,0,sizeof(bins));
#endif
    int nc=0;
    for(int i=0;i<SIZE;i++)pmap[i]=-1;
    memset(kernel,0,sizeof(kernel));
    for(int x=0;x<123;x++)for(int y=0;y<123;y++){
        int t=OFFSET+w[x]+w[y];if(pmap[t]<0)pmap[t]=nc++;
        int p=pmap[t],z=look[t],j=shells[x]+shells[y];
        double v=variance[x]*variance[y],b=z<0?0:pair(z,j);
#ifdef HISTOGRAM
        REQUIRE(p<830);
        shape2[0][p].t[j]+=v/36;
        shape2[1][p].t[j]+=v/36;
        shape2[2][p].t[j]-=v*b/6;
        shape2[3][p].t[j]+=v*b*b;
#endif
        for(int l=0;l<=72;l++){
            kernel[0][p][l]+=v/(2.974*10+9*(l+j))/36.;
            double d=v/(2.974*9+9*(l+j));
            kernel[1][p][l]+=d/36.;
            kernel[2][p][l]-=d*b/6.;
            kernel[3][p][l]+=d*b*b;
        }
    }
    REQUIRE(nc==829);
#ifdef HISTOGRAM
    for(int a=0;a<4;a++)for(int p=0;p<nc;p++)compact(&shape2[a][p]);
    for(int x=0;x<123;x++){
        for(int z=0;z<123;z++){
            int p=pmap[OFFSET+w[x]-w[z]];if(p<0)continue;
            for(int j=0;j<=18;j++)shape3[x].t[j+shells[z]]+=variance[z]*shape2[0][p].t[j];
        }
        compact(&shape3[x]);
    }
#endif
    return 0;
}
typedef struct{int x,l;double v;} Entry;
static Entry set[2][4096];
static double mat[2][4096];
static int nx[4096],head0[123];
static int ids[2][4096];
static double sums[4][4],pos[4][4];
static U ops[4][4];
static int group(size_t L,size_t R,int f){
    int g[48],p,j,cnt[2]={0};
    double scale;
    int order=stabilizer(list[L].tag>>13,f,g,&p,&j,&scale);
    REQUIRE(order && !(48%order));
    for(size_t i=L;i<R;){
        U t=list[i].tag;double z=0;
        do{z+=list[i++].value;}while(i<R && list[i].tag==t);
        int d=(t>>12)&1,x=(t>>5)&127,l=t&31;
        for(int h=0;h<order;h++){
            int k=action[g[h]][x]*32+l;
            if(!ids[d][k])ids[d][k]=++cnt[d],set[d][cnt[d]-1]=(Entry){k>>5,l,0};
            mat[d][k]+=z;
        }
    }
    for(int d=0;d<2;d++)for(int u=0;u<cnt[d];u++){
        Entry *e=&set[d][u];int k=e->x*32+e->l;
        e->v=mat[d][k];mat[d][k]=0;ids[d][k]=0;
    }
    scale/=(48.*order);
    for(int a=0;a<4;a++){
        int m=a?9:10,r=a==3?2:3,s0=a>=2?2:3;
        int k=r+s0+f-m;
        if(k<0 || k>s0)continue;
        int A=m-r-6,B=m-s0-6;
        int left=cnt[A],right=cnt[B];
        if(!k){
            for(int h=0;h<123;h++)head0[h]=-1;
            for(int h=right-1;h>=0;h--){
                int u=set[B][h].x;
                nx[h]=head0[u];head0[u]=h;
            }
        }
#ifdef HISTOGRAM
        double local[91]={0};
#endif
        double accum=0,price=0;
        U work=0;
        for(int i=0;i<left;i++){
            Entry e=set[A][i];
            int x=e.x;
            int beg=A==B?i:0;
            if(!k){
                int u=leg(-p-w[x]);
                if(u<0)continue;
                beg=head0[u];
            }
            for(int t=beg;t>=0 && t<right;t=k?t+1:nx[t]){
                if(A==B && t<i)continue;
                Entry h=set[B][t];
                int y=h.x, v=p+w[x]+w[y],l=j+e.l+h.l;
#ifdef HISTOGRAM
                double coeff=e.v*h.v*(A==B && i!=t?2:1);
                if(k<2){
                    int z=k?leg(v):61;
                    if((!k && v)||z<0)continue;
                    int j0=k?shells[z]:0;
                    double br=r==3?-1./6:pair(x,h.l+j0);
                    double bs=s0==3?-1./6:pair(y,e.l+j0);
                    REQUIRE(l+j0<=90);
                    local[l+j0]+=coeff*(k?variance[z]:1)*br*bs;
                }else{
                    Row*row;
                    if(k==2){
                        int idx=pmap[OFFSET+v];if(idx<0)continue;
                        row=&shape2[a][idx];
                    }else{
                        REQUIRE(v==w[x] && x==y);
                        row=&shape3[x];
                    }
                    for(int i0=0;i0<row->count;i0++){
                        int h0=row->idx[i0];
                        REQUIRE(l+h0<=90);
                        local[l+h0]+=coeff*row->t[h0];
                    }
                }
                work++;
#else
                double val;
                if(k<2){
                    int z=k?leg(v):61;
                    if((!k && v)||z<0)continue;
                    int j0=k?shells[z]:0;
                    double br=r==3?-1./6:pair(x,h.l+j0);
                    double bs=s0==3?-1./6:pair(y,e.l+j0);
                    val=(k?variance[z]:1)*br*bs/(2.974*m+9*(l+j0));
                }else if(k==2){
                    int idx=pmap[OFFSET+v];if(idx<0)continue;
                    REQUIRE(l<=72);
                    val=kernel[a][idx][l];
                }else{
                    REQUIRE(v==w[x] && x==y);
                    val=0;
                    for(int z=0;z<123;z++){
                        int idx=pmap[OFFSET+v-w[z]];
                        if(idx>=0)val+=variance[z]*kernel[a][idx][l+shells[z]];
                    }
                }
                double q=val*e.v*h.v*(A==B && i!=t?2:1);
                accum+=q;price+=fabs(q);work++;
#endif
            }
        }
        double factor=scale*fac[r]*fac[s0]/fac[k];
#ifdef HISTOGRAM
        for(int j0=0;j0<91;j0++)bins[a][j0]+=factor*local[j0];
#endif
        sums[a][k]+=factor*accum;
        pos[a][k]+=factor*price;ops[a][k]+=work;
    }
    return 0;
}
API int runfold(const byte*a,int m,const byte*b,int n,int f,U cap,double*res,U*report){
    REQUIRE(f>=3 && f<=7 && cap);
    prepare();REQUIRE(!kernels());
    limit=cap;used=0;
    list=malloc(sizeof(Item)*limit);REQUIRE(list);
    memset(sums,0,sizeof(sums));memset(pos,0,sizeof(pos));memset(ops,0,sizeof(ops));
    REQUIRE((f==7||!collect(a,m,7,f)) && (f==3||!collect(b,n,8,f)));
    REQUIRE(!radix());
    U nf=0;
    for(size_t i=0;i<used;){
        size_t j=i+1;U q=list[i].tag>>13;
        while(j<used && (list[j].tag>>13)==q)j++;
        REQUIRE(!group(i,j,f));i=j;nf++;
    }
    free(list);list=NULL;
    memcpy(res,sums,sizeof(sums));memcpy(res+16,pos,sizeof(pos));memcpy(report,ops,sizeof(ops));
    report[16]=nf;report[17]=used;
    return 0;
}
