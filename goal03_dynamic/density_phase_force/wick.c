/* Exact integer interval assembly of D.grad Q_s and Hermite mass bins. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint64_t U;
typedef int64_t I;
typedef unsigned char byte;
typedef __int128 Big;
typedef struct {byte n,k,h[6];int u,v;I lo,hi;} Row;
typedef struct {byte h[3],m;int next,delta;} Candidate;
typedef struct {U key;I lo,hi;} Bin;
#define CHECK(x) do {if(!(x)) {status=-__LINE__;goto done;}}while(0)
#define MASK ((1u<<21)-1)
#define W 81921
#define S 10000000000000LL
#define B 1000000000000000LL
#define INF 1000000000000000LL
#define COUNTS 131073
#ifdef TEST
static Big moments[2][8][2];
API void signed_totals(Big* a){memcpy(a,moments,sizeof(moments));}
#endif
static int tag(int i){
    U v=(i+1)*11400714819323198485ULL;
    return (int)(((v^(v>>17))*0xc2b2ae3d27d4eb4fULL)>>51);
}
#define ADD(L,X) {CHECK((Big)(L)+(Big)(X)<=UINT64_MAX);L+=(X);}
API int force(const int *mode,const int *q,const Row *rows,int n,int target,int nb,U *out,U *stats){
    int status=0;
    int *head=calloc((size_t)COUNTS*4*nb,sizeof(int));
    Candidate *pool=calloc(340000,sizeof(Candidate));
    Bin *bins=calloc(MASK+1,sizeof(Bin));
    int* lookup=calloc(COUNTS,sizeof(int));
    CHECK(head&&pool&&bins&&lookup);
#ifdef TEST
    memset(moments,0,sizeof(moments));
#endif
    CHECK(sizeof(Row)==32&&nb>0&&(nb&(nb-1))==0);
    int K[123];
    for(int i=0;i<123;i++){
        lookup[mode[i]+65536]=1;
        K[i]=(q[i]-1487)/500;
        CHECK(q[i]>0&&K[i]*500+1487==q[i]);
    }
    int total=0;
    for(int a=-1;a<123;a++)for(int b=-1;b<=(a<0?-1:a);b++)for(int c=-1;c<=(b<0?-1:b);c++){
        int k=(a>=0)+(b>=0)+(c>=0);
        int mom=(a<0?0:mode[a])+(b<0?0:mode[b])+(c<0?0:mode[c]);
        int t=(a<0?0:tag(a))+(b<0?0:tag(b))+(c<0?0:tag(c));
        if(k==3&&!lookup[mom+65536])continue;
        CHECK(total<339999&&abs(mom)<=65536);
        int id=((k*COUNTS+mom+65536)*nb)+(t&(nb-1));
        Candidate *v=pool+(++total);
        v->h[0]=(byte)a;v->h[1]=(byte)b;v->h[2]=(byte)c;
        v->m=k<2?1:k==2?(a==b?1:2):(a==c?1:a==b||b==c?3:6);
        v->delta=(a<0?0:K[a])+(b<0?0:K[b])+(c<0?0:K[c]);
        v->next=head[id];head[id]=total;
    }
    for(int b=0;b<nb;b++){
        int count=0;
        for(int i=0;i<n;i++){
            const Row *r=rows+i;
            int d=r->n+r->k,rem=mode[target],h=b;
            CHECK(d<=7&&r->k<=3&&r->n<=4&&r->lo<=r->hi);
            for(int j=0;j<r->n;j++){rem-=mode[r->h[j]];h-=tag(r->h[j]);}
            if(abs(rem)>65536)continue;
            int id=((r->k*COUNTS+rem+65536)*nb)+(h&(nb-1));
            for(int s=head[id];s;s=pool[s].next){
                Candidate v=pool[s];CHECK(d);
                int factor=(r->u+r->v*v.delta)*v.m;
                if(!factor)continue;
                int u=0,k=r->k;
                U word=1;
                while(u<r->n||k){
                    if(u<r->n&&(!k||r->h[u]<v.h[k-1]))word=(word<<7)+r->h[u++];
                    else word=(word<<7)+v.h[--k];
                }
                int off=(int)((word*11400714819323198485ULL)>>43);
                while(bins[off].key&&bins[off].key!=word)off=(off+1)&MASK;
                Bin *z=bins+off;
                if(!z->key){CHECK(++count<1800000);z->key=word;}
                Big lo=(Big)z->lo+(Big)factor*(factor>0?r->lo:r->hi);
                Big hi=(Big)z->hi+(Big)factor*(factor>0?r->hi:r->lo);
                CHECK(-INF<=lo&&lo<=hi&&hi<=INF);
                z->lo=(I)lo;z->hi=(I)hi;stats[d]++;
            }
        }
        if((U)count>stats[16])stats[16]=(U)count;
        for(int i=0;i<=MASK;i++){
            Bin z=bins[i];if(!z.key)continue;
            int d=0,m=1,mul=1,h[7],sum=0;
            while(z.key!=1){
                int x=z.key&127;z.key>>=7;
                CHECK(d<7&&x<123);
                m=d&&h[d-1]==x?m+1:1;mul*=m;
                h[d++]=x;sum+=mode[x];
            }
            CHECK(sum==mode[target]);
#ifdef TEST
            int factor=1;
            for(int j=0;j<d;j++)factor*=1+((h[j]*h[j]+7*h[j]+45)%13)%3;
            moments[0][d][0]+=z.lo;moments[0][d][1]+=z.hi;
            moments[1][d][0]+=(Big)z.lo*factor;moments[1][d][1]+=(Big)z.hi*factor;
#endif
            stats[8+d]++;
            I max=z.hi>-z.lo?z.hi:-z.lo;
            // 5040*10^30*500 < 2^127. Each covariance division rounds upwards.
            Big val=(Big)max*max*mul;
            for(int j=0;j<d;j++)val=(val*500+q[h[j]]-1)/q[h[j]];
            const Big den=(Big)S*S/B;
            val=(val+den-1)/den;
            CHECK(val<=UINT64_MAX);
            U w=(U)val;U *bin=out+d*4*W+40960;
            ADD(bin[0],w);
            if(d>=2)for(int j=0;j<d;j++){
                int x=mode[h[j]];ADD(bin[W+x],w);
                if(d>=4)for(int k=0;k<j;k++){
                    int y=x+mode[h[k]];ADD(bin[2*W+y],w);
                    if(d>=6)for(int l=0;l<k;l++){
                        int z=y+mode[h[l]];ADD(bin[3*W+z],w);
                    }
                }
            }
            bins[i]=(Bin){0};
        }
    }
done:
    free(head);free(pool);free(bins);free(lookup);
    return status;
}
