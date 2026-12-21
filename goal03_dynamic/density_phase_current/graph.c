/* Sparse blocks with exact orbit indices and a factorized rank-preserving exchange. */
#include "../density_oct/basis.c"
#include <math.h>
enum {HCAP=1<<20,MAXN=220000};
typedef struct {U key; int pos;} Lookup;
static Lookup words[HCAP],context[HCAP];
static byte rows[MAXN][8];
static int count,low,nc;
static double freq[MAXN],norm[MAXN],orp[MAXN],en[123],w0[123];
static double C0,C1;
static Lookup *slot(Lookup*map,U key){
    U h=(key*11400714819323198485ULL)>>44;
    while(map[h].pos && map[h].key!=key)h=(h+1)&(HCAP-1);
    return map+h;
}
static int putword(byte*H,int n){
    int st;
    U key=minimum(H,n,&st);
    REQUIRE(st && 48%st==0 && pack(H,n)==key);
    key|=((U)n<<56);
    Lookup*dest=slot(words,key);
    REQUIRE(!dest->pos && count<MAXN);
    dest->pos=count+1;dest->key=key;
    double v=st/48.,f=0;
    for(int i=0,b=0;i<n;i++){
        b=i && H[i]==H[i-1]?b+1:1;
        v*=b*w0[H[i]];f+=en[H[i]];
    }
    orp[count]=48/st;norm[count]=sqrt(v);freq[count]=f;
    memcpy(rows[count],H,n);count++;
    return 0;
}
static int complete(byte*H,int j,int sum){
    if(j==4){
        int p=OFFSET-sum;
        for(int i=0;i<np[p];i++){
            if(pa[p][i]<H[3])continue;
            H[4]=pa[p][i];H[5]=pb[p][i];int st;
            if(pack(H,6)==minimum(H,6,&st)){int u=putword(H,6);if(u)return u;}
        }
        return 0;
    }
    for(int i=j?H[j-1]:0;i<123;i++){
        if(j?first[i]<H[0]:first[i]!=i)continue;
        H[j]=i;int st;
        if(pack(H,j+1)==minimum(H,j+1,&st)){int u=complete(H,j+1,sum+w[i]);if(u)return u;}
    }
    return 0;
}
API int setup(int m,byte*data,double bias,double linear){
    memset(words,0,sizeof(words));memset(context,0,sizeof(context));
    count=0;nc=0;
    C0=bias;C1=linear;
    for(int i=0;i<123;i++){en[i]=s[i]/500.;w0[i]=500./s[i];}
    for(int i=0;i<m;i++){byte*H=data+8*i;int u=putword(H,H[7]);if(u)return u;}
    low=m;
    byte H[8];int u=complete(H,0,0);
    if(u)return u;
    REQUIRE(count-low==165966);
    return count;
}
API int dump(byte*keys,double*W,double*Q,double*O){
    memcpy(keys,rows+low,(count-low)*8);memcpy(W,norm,count*sizeof(double));
    memcpy(Q,freq,count*sizeof(double));memcpy(O,orp,count*sizeof(double));return low;
}
typedef struct {int at;double down,up;} Edge;
static Edge *shorter,*same;
static int*where;
static int n1,n2;
static int trim(int row,byte*H,int mask){
    int sum=0,n=0,k=0,leader=1,st;
    byte P[4],B[7];
    for(int i=0;i<6;i++)if(mask>>i&1){
        if(i && H[i]==H[i-1] && !(mask>>(i-1)&1))leader=0;
        P[k++]=H[i];sum+=w[H[i]];
    }else B[n++]=H[i];
    if(k==2){
        U key=minimum(B,4,&st);
        Lookup*ctx=slot(context,key);
        if(!ctx->pos){ctx->key=key;ctx->pos=++nc;REQUIRE(nc<HCAP/2);}
        double b=leader?orp[row]*st/48.*(P[0]==P[1]?.5:1.):0.;
        same[n2++]=(Edge){ctx->pos-1,-w0[P[0]]-w0[P[1]],b};
    }
    if(!sum){
        double v=0.;
        if(k==1)v=C0;
        else if(k==2)v=C1*(w0[P[0]]+w0[P[1]]);
        else if(k==3){
            for(int i=0;i<3;i++){
                int a=P[(i+1)%3],b=P[(i+2)%3];
                v+=2*(.01*(en[a]+en[b]-en[P[i]]-2.974)-.412)*w0[a]*w0[b];
            }
        }else v=-(en[P[0]]+en[P[1]]+en[P[2]]+en[P[3]])*w0[P[0]]*w0[P[1]]*w0[P[2]]*w0[P[3]];
        int l=slot(words,minimum(B,n,&st)|((U)n<<56))->pos-1;
        REQUIRE(l>=0 && l<low);
        shorter[n1++]=(Edge){l,v,0};
    }
    if(k<2 || k>3)return 0;
    int j=look[OFFSET+sum];
    if(j<0)return 0;
    int m=1;
    for(int i=0;i<n;i++)m+=B[i]==j;
    B[n]=j;
    int l=slot(words,minimum(B,n+1,&st)|((U)(n+1)<<56))->pos-1;
    REQUIRE(l>=0 && l<low);
    int x=P[0],y=P[1];
    double d,r;
    if(k==2){
        d=2*((.01*(en[j]+en[y]-en[x]-2.974)-.412)*w0[y]+(.01*(en[j]+en[x]-en[y]-2.974)-.412)*w0[x]);
        r=(x==y?1:2)*(.01*(en[x]+en[y]-en[j]-2.974)-.412);
    }else{
        int z=P[2];
        d=-w0[x]*w0[y]-w0[x]*w0[z]-w0[y]*w0[z];
        r=x==z?(-1./6):(x==y||y==z?-.5:-1.);
    }
    shorter[n1++]=(Edge){l,d,leader?m*r*orp[row]/orp[l]:0.};
    return 0;
}
static double *buf;
API int buildgraph(int*meta){
    n1=0;n2=0;
    int size=count-low;
    shorter=malloc((size_t)91*size*sizeof(Edge));same=malloc((size_t)15*size*sizeof(Edge));
    where=malloc((size+1)*sizeof(int));REQUIRE(shorter && same && where);
    where[0]=0;
    for(int i=low;i<count;i++){
        for(int k=1;k<64;k++)if(__builtin_popcount(k)<=4){
            int j=trim(i,rows[i],k);if(j)return j;
        }
        where[i+1-low]=n1;
    }
    REQUIRE(n2==15*size);
    buf=malloc(nc*sizeof(double));REQUIRE(buf);
    meta[0]=n1;meta[1]=n2;meta[2]=nc;
    return 0;
}
API void cleanup(void){free(shorter);free(same);free(where);free(buf);}
API void adjoint(const double*x,double*y){
    memset(buf,0,nc*sizeof(double));
    for(int i=low;i<count;i++){
        int b=i-low;
        double v=x[i],q=0;
        for(int t=where[b];t<where[b+1];t++){
            Edge e=shorter[t];y[e.at]+=v*e.up;q+=e.down*x[e.at];
        }
        y[i]=q+v*(6*C1-freq[i]);
        for(int t=15*b;t<15*b+15;t++){Edge e=same[t];buf[e.at]+=v*e.up;}
    }
    for(int i=low;i<count;i++){
        double q=0;
        for(int t=15*(i-low);t<15*(i-low+1);t++){Edge e=same[t];q+=e.down*buf[e.at];}
        y[i]+=q;
    }
}
API void operate(const double*x,double*y){
    memset(buf,0,nc*sizeof(double));
    for(int i=low;i<count;i++){
        int b=i-low;
        double v=x[i],q=0;
        for(int t=where[b];t<where[b+1];t++){
            Edge e=shorter[t];y[e.at]+=v*e.down;q+=e.up*x[e.at];
        }
        y[i]=q+v*(6*C1-freq[i]);
        for(int t=15*b;t<15*b+15;t++){Edge e=same[t];buf[e.at]+=v*e.down;}
    }
    for(int i=low;i<count;i++){
        double q=0;
        for(int t=15*(i-low);t<15*(i-low+1);t++){Edge e=same[t];q+=e.up*buf[e.at];}
        y[i]+=q;
    }
}
