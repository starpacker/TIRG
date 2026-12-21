/* All contractions of -H + D.grad on a sparse seven- or eight-leg trial.
   One output degree per pass. The final leg is fixed by momentum. */
#include "../density_oct/basis.c"
#include <math.h>
typedef int64_t L;
typedef struct {U k; L z; int err,st;} Cell;
typedef struct {U k; int freq,eps; L norm;} Row;
typedef struct {L x;byte h[8];} Input;
static Cell *table;
static U slots,used,ops;
static int deg;
static L bias,linear;
static int fac[]={1,1,2,6,24,120,720,5040,40320,362880,3628800};
static U key9(const byte*h,int n,int*st){
    int best=123,fixed=0;
    U mask=0,key=UINT64_MAX;
    for(int j=0;j<n;j++){
        int x=h[j];
        if(first[x]<best){best=first[x];mask=0;}
        if(first[x]==best)mask|=move[x];
    }
    while(mask){
        int r=__builtin_ctzll(mask);
        mask&=mask-1;
        byte b[10];
        for(int i=0;i<n;i++){
            int j=i;
            byte u=action[r][h[i]];
            while(j&&b[j-1]>u){b[j]=b[j-1];j--;}
            b[j]=u;
        }
        U a=pack(b,n-1);
        if(a<key){key=a;fixed=1;}
        else if(a==key)fixed++;
    }
    *st=fixed;
    return key|((U)1<<63);
}
static int term(const byte *h,I coeff,I denom,int uncert){
    REQUIRE(denom>0);
    int st;
    U k=key9(h,deg,&st);
    REQUIRE(st>0&&48%st==0);
    U i=((k^(k>>27))*11400714819323198485ULL);
    i=(i^(i>>29))&(slots-1);
    while(table[i].k&&table[i].k!=k)i=(i+1)&(slots-1);
    Cell *a=table+i;
    if(!a->k){
        REQUIRE(++used<slots*4/5);
        a->k=k;a->st=st;
    }
    REQUIRE(a->st==st);
    I u=coeff/denom;
    int e=uncert+(coeff%denom!=0);
    REQUIRE(u>-((I)1<<60)&&u<((I)1<<60));
    REQUIRE(!__builtin_add_overflow(a->z,(L)u,&a->z));
    REQUIRE(!__builtin_add_overflow(a->err,e,&a->err));
    ops++;
    return 0;
}
static int column(const byte*h,int n,L value){
    REQUIRE(value>-((L)1<<54)&&value<((L)1<<54));
    int en=0,mom=0;
    for(int i=0;i<n;i++){REQUIRE(h[i]<123);en+=s[h[i]];mom+=w[h[i]];}
    REQUIRE(!mom&&n<=8&&n>=7);
    if(n==deg){int rc=term(h,-(I)en*value,500,0);if(rc)return rc;}
    for(int i=0;i<n;i++)for(int mask=0;mask<(1<<n);mask++){
        if((mask>>i)&1)continue;
        int b=__builtin_popcount(mask);
        int l=deg-n+1+b;
        if(l<0||l+b>3)continue;
        int m=l+b;
        int p=w[h[i]],j0=0,r=0;
        byte leg[10],c[3];
        I a=value,d=1;
        for(int j=0;j<n;j++)if(i!=j){
            if((mask>>j)&1){p+=w[h[j]];a*=500;d*=s[h[j]];c[r++]=122-h[j];}
            else leg[j0++]=h[j];
        }
        REQUIRE(j0+l==deg&&r==b);
        if(!l&&p)continue;
        if(l==1&&look[OFFSET+p]<0)continue;
        int uncert=0;
        if(m<=1){
            a*=m?linear:bias;
            d*=(I)1000000000000000000LL;
            uncert=1;
        }else if(m==3)a=-a;
        if(l<2){
            if(l)leg[j0]=c[r]=look[OFFSET+p];
            if(m==2){
                int t=look[OFFSET+w[c[0]]+w[c[1]]];
                REQUIRE(t==h[i]);
                a*=2*(s[c[0]]+s[c[1]]-s[t]-1487-20600);
                d*=50000;
            }
            int rc=term(leg,a,d,uncert);if(rc)return rc;
        }else{
            for(int v=0;v<(l==3?123:1);v++){
                if(l==3)leg[j0]=v;
                int code=OFFSET+p-(l==3?w[v]:0);
                for(int k=0;k<np[code];k++){
                    int x=pa[code][k],y=pb[code][k];
                    if(l==3&&x<v)continue;
                    leg[deg-2]=x;leg[deg-1]=y;
                    int f=x==y?2:1;
                    if(l==3&&v==x)f=x==y?6:2;
                    I u=a,z=d*f;
                    if(m==2){
                        REQUIRE(l==2);
                        u*=2*(s[x]+s[y]-s[h[i]]-1487-20600);
                        z*=50000;
                    }
                    int rc=term(leg,u,z,0);if(rc)return rc;
                }
            }
        }
    }
    return 0;
}
API int apply(int n,int logsize,L bias0,L linear0,Input*src,int count,const char *filename,L *stats){
    REQUIRE(n>=3&&n<=10&&logsize>=8&&logsize<=28);
    REQUIRE(sizeof(Row)==24&&sizeof(Cell)==24&&sizeof(Input)==16);
    slots=(U)1<<logsize;used=0;ops=0;deg=n;bias=bias0;linear=linear0;
    table=calloc(slots,sizeof(Cell));REQUIRE(table);
    for(int i=0;i<count;i++){
        int j=(src[i].h[7]==255?7:8);
        int rc=column(src[i].h,j,src[i].x);
        if(rc){free(table);return rc;}
    }
    FILE*f=fopen(filename,"wb");REQUIRE(f);
    for(U i=0;i<slots;i++)if(table[i].k){
        Cell a=table[i];
        Row b;
        b.k=a.k^((U)1<<63);
        byte H[10];
        int m=0;
        for(int j=deg-2;j>=0;j--){H[j]=(b.k>>(7*(deg-2-j)))&127;REQUIRE(H[j]<123);m+=w[H[j]];}
        REQUIRE(abs(m)<OFFSET);
        int last=look[OFFSET-m];REQUIRE(last>=H[deg-2]);
        H[deg-1]=last;
        b.freq=0;
        double w2=a.st/48.;
        for(int j=0,r=1;j<deg;j++){
            r=j&&H[j]==H[j-1]?r+1:1;
            w2*=r*500./s[H[j]];
            b.freq+=s[H[j]];
        }
        double g=sqrt(w2*500./b.freq)*((double)((U)1<<46)/1e8);
        double val=g*a.z,er=g*a.err+fabs(val)*1e-13;
        REQUIRE(fabs(val)<((U)1<<55)&&er<2147483600.);
        b.norm=(L)val;
        b.eps=2+(int)er;
        REQUIRE(fwrite(&b,24,1,f)==1);
    }
    free(table);
    REQUIRE(fclose(f)==0);
    stats[0]=used;stats[1]=ops;
    return 0;
}
