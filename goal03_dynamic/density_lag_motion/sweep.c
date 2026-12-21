/* Directed real products with zero or one cross-contraction, shell shards. */
#undef NDEBUG
#include <assert.h>
#include <stdio.h>
#include <math.h>
typedef struct {U key;I lo,hi;} Wick;
typedef struct {U key;int st;Big lo,hi;} Cell;
typedef struct {I lo,hi;byte z[5],l;int next;} Entry;
static Wick *words;
static int splitT[2],used;
static Entry pool2[30000];
static int tab[124][6][128];
static int start[2],active;
static byte action[48][123],first[123];
static U move[123];
static int rate[123],hashes[123];
static inline int bin(int x){return (int)(((U)x)&(active-1));}
API void init_hi(const byte*g,const int*q,int nb) {
    assert(nb>=1&&nb<=128&&(nb&(nb-1))==0);
    active=nb;
    memcpy(action,g,sizeof(action));memcpy(rate,q,sizeof(rate));
    words=malloc(3100000*sizeof(Wick)); assert(words);
    for(int i=0;i<123;i++){
        assert(rate[i]==rate[122-i]);
        int shell=(rate[i]-1487)/4500;
        assert(rate[i]==1487+4500*shell);
        U x=(U)shell+5791237U;
        x=(x^(x>>9))*0x9e3779b97f4a7c15ULL;
        x=(x^(x>>29))*0xc2b2ae3d27d4eb4fULL;
        hashes[i]=(int)(x>>56);
        first[i]=123;
        for(int r=0;r<48;r++){
            int a=action[r][i];assert(a<123&&rate[a]==rate[i]);
            if(first[i]>a){first[i]=a;move[i]=0;}
            if(first[i]==a)move[i]|=(U)1<<r;
        }
    }
}
static void store(int d,const int*h,I a,I b){
    if(d<2||(!a&&!b))return;
    U word=d;
    for(int i=0;i<d;i++)word=(word<<7)|h[i];
    assert(used<3100000);
    words[used++]=(Wick){word,a,b};
}
API void close_row(int side){
    splitT[side]=used;
}
API void configure(const Entry*z,const U*keys,int n,void*ignored){
    assert(sizeof(Entry)==32);
    int cnt=0;memset(tab,0,sizeof(tab));
    for(int j=0;j<n;j++){
        if(keys[j]>255)continue;
        int i=keys[j]==1?123:(keys[j]&127);
        Entry v=z[j];
        assert((keys[j]==1||keys[j]>=128)&&v.lo<=v.hi&&v.lo>=-INF&&v.hi<=INF&&v.l<=5);
        int a=0;for(int l=0;l<v.l;l++)a+=hashes[v.z[l]];
        int k=bin(a);v.next=tab[i][v.l][k];
        assert(++cnt<30000);
        tab[i][v.l][k]=cnt;pool2[cnt]=v;
    }
}
static inline U least(const byte *h,int n,int*st){
    U mask=0;int best=123;
    for(int i=0;i<n;i++){
        int a=h[i];
        if(best>first[a]){best=first[a];mask=0;}
        if(best==first[a])mask|=move[a];
    }
    int fixed=0;U key=UINT64_MAX;
    while(mask){
        int r=__builtin_ctzll(mask);
        mask&=mask-1;
        byte b[8];
        for(int i=0;i<n;i++){
            byte x=action[r][h[i]];int j=i;
            while(j&&b[j-1]>x){b[j]=b[j-1];j--;}
            b[j]=x;
        }
        U a=0;
        for(int i=0;i<n;i++)a=(a<<7)|b[i];
        if(a<key){key=a;fixed=1;}
        else if(a==key)fixed++;
    }
    assert(fixed>0&&48%fixed==0);*st=fixed;
    return key|(1ULL<<62);
}
#define MX (1<<21)
static Cell *entries;
static int total;
static U ops,zero;
API void begin_table(){
    total=0;ops=0;zero=0;
    entries=calloc(MX,sizeof(Cell));assert(entries);
}
API int run_hi(int shard,int n,int side){
    assert(n==7||n==8);
    for(int z=side?splitT[0]:0;z<splitT[side];z++){
        const Wick row=words[z];
        U key=row.key;
        byte h[8];
        int d=0,hash=0;
        while(key>=128){
            int i=key&127;hash+=hashes[i];h[d++]=i;
            key>>=7;
        }
        assert((int)key==d);
        if(d+5<n)continue;
        for(int r=-1;r<d;r++){
            int j=r<0?123:h[r];
            int k=n-d+(r>=0);
            if(k>5)continue;
            int a=bin(shard-hash+(r<0?0:hashes[j]));
            for(int it=tab[j][k][a];it;it=pool2[it].next){
                Entry x=pool2[it];int t=0;
                byte u[8];
                for(int l=0;l<d;l++)if(l!=r)u[t++]=h[l];
                for(int l=0;l<k;l++)u[t++]=x.z[l];
                int st=0;
                assert(t==n);
                U wc=least(u,n,&st);
                int off=(int)(((wc^(wc>>26))*0x9e3779b97f4a7c15ULL)>>43);
                while(entries[off].key&&entries[off].key!=wc)off=(off+1)&(MX-1);
                Cell*e=entries+off;
                if(!e->key){
                    e->key=wc;e->st=st;
                    if(++total>=MX*9/10)return -1;
                }
                assert(e->st==st);
                Big a1=(Big)x.lo*row.lo,a2=(Big)x.hi*row.lo,a3=(Big)x.lo*row.hi,a4=(Big)x.hi*row.hi;
                Big lo=a1<a2?a1:a2,hi=a1>a2?a1:a2;
                if(lo>a3)lo=a3;if(lo>a4)lo=a4;if(hi<a3)hi=a3;if(hi<a4)hi=a4;
                assert(!__builtin_add_overflow(e->lo,lo,&e->lo));
                assert(!__builtin_add_overflow(e->hi,hi,&e->hi));
                ops++;
            }
        }
    }
    return total;
}
API void finalize(int n,int shard,U*results,Big*sum){
    Big val=0;
    for(int k=0;k<MX;k++){
        Cell p=entries[k];
        if(!p.key)continue;
        U t=p.key^(1ULL<<62);
        double c=p.st/48.;
        int r=1,hash=0,prev=123;
        for(int j=0;j<n;j++){
            int i=t&127;t>>=7;
            assert(i<=prev&&i<123);
            hash+=hashes[i];r=prev==i?r+1:1;prev=i;
            c*=r*500./rate[i];
        }
        assert(!t&&bin(hash)==shard&&p.lo<=p.hi);
        double u=fabs((double)p.lo),v=fabs((double)p.hi);
        double w=(u<v?v:u)*sqrt(c)*1.e-11;
        assert(w<4.0e17);
        U a=1+(U)(w*(1.+1.e-12));
        assert(!__builtin_add_overflow(val,(Big)a*a,&val));
    }
    *sum=val;
    results[0]=ops;results[1]=total;
    free(entries);entries=0;
}
API void release_hi(){free(words);}
