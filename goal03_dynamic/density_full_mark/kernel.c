/* Pilot in polynomial Wick coordinates. Keep spectator momentum and all forces.
   b=0,1 combined exactly by output. b>=2 first priced without final symmetrization. */
#include "../density_oct/basis.c"
#include <math.h>
typedef struct{U key;double v,u;} Rec;
typedef struct{byte n,h[7];double c;} Term;
typedef struct{int a,b;double amp;} Label;
static int root,elements;
static double cov[123],g1,g0;
static double pc[SIZE][3],tc[123];
static U counts[10][4];
static double table[10][4];
static Rec *dict;
static U mask,count;
static int hashes,shard;
static inline U orient(const byte*h,int n){
    U best=~(U)0;
    for(int j=0;j<elements;j++){
        byte a[7];
        for(int l=0;l<n;l++){
            int k=l;
            byte u=action[j][h[l]];
            while(k && a[k-1]>u){a[k]=a[k-1];k--;}
            a[k]=u;
        }
        U y=pack(a,n);
        if(y<best)best=y;
    }
    return best;
}
static inline int orbit_size(const byte*h,int n){
    int hits=0;
    for(int j=0;j<elements;j++){
        int ok=1;
        for(int l=0;l<n;l++){
            int x=action[j][h[l]];
            int m=0;
            for(int i=0;i<n;i++)m+=(h[i]==x)-(h[i]==h[l]);
            if(m){ok=0;break;}
        }
        hits+=ok;
    }
    return elements/hits;
}
static inline double norm2(const byte*h,int n){
    double x=1;
    for(int j=0,t=1;j<n;j++){
        t=j && h[j]==h[j-1]?t+1:1;
        x*=cov[h[j]]*t;
    }
    return x/orbit_size(h,n);
}
static inline double weight2(int i,int j,int k){
    return (s[i]+s[j]-s[k]-22087)/50000.;
}
API int configure(const byte*perms,int groups,int mom){
    elements=groups;root=mom;
    REQUIRE(groups && groups<=8);
    memcpy(action,perms,groups*123);
    g0=-.824-.824*.824*.824/6;
    g1=2.974-1-.824*.824/2;
    for(int i=0;i<123;i++){
        cov[i]=500./s[i];
        g1-=.5*cov[i];
        g0+=((s[i]-1487)/25000.-.412)*cov[i];
    }
    memset(pc,0,sizeof(pc));memset(tc,0,sizeof(tc));
    for(int i=0;i<123;i++)for(int j=0;j<123;j++){
        int p=OFFSET+w[i]+w[j],k=look[p];
        double a=cov[i]*cov[j],v=k<0?0:weight2(i,j,k);
        pc[p][0]+=a;pc[p][1]+=a*v;pc[p][2]+=a*v*v;
        for(int z=0;z<123;z++){
            k=look[p+w[z]];
            if(k>=0)tc[k]+=a*cov[z]/36;
        }
    }
    return 0;
}
static int add(const byte*h,int n,double u,double v){
    U key=orient(h,n)+1;
    U a=key*11400714819323198485ULL;
    if(((a>>56)&(hashes-1))!=shard)return 0;
    U i=(a>>32)&mask;
    while(dict[i].key && dict[i].key!=key)i=(i+1)&mask;
    Rec*r=dict+i;
    if(!r->key){
        r->key=key;
        if(++count*5>4*mask)return 1;
    }
    r->v+=v;r->u+=u;
    return 0;
}
static int extract(const Term*src,int m,int n,int mode){
    int sub[8][5][40],num[8][5]={{0}};
    for(int j=1;j<=7;j++)for(int k=1;k<(1<<j);k++){
        int a=__builtin_popcount(k);
        if(a<=4)sub[j][a][num[j][a]++]=k;
    }
    for(int t=0;t<m;t++){
        int r=src[t].n;
        const byte*h=src[t].h;
        // mode 0 is final outputs n for b=0,1. Mode 2 keeps n spectators.
        if(r<n || r>n+4)continue;
        if(!mode && r==n && add(h,n,0,src[t].c*g1*n))return 1;
        if(mode && (r<n+1 || r>n+2))continue;
        for(int b=0;b<=(mode==0);b++){
            int a=r-n+b;
            if(!a || a>4-b || (!mode && a==1 && b==1))continue;
            for(int i=0;i<num[r][a];i++){
                int k=sub[r][a][i],p=0;
                byte u[7],v[4];int d=0,e=0;
                for(int j=0;j<r;j++){
                    if((k>>j)&1){v[e++]=h[j];p+=w[h[j]];}
                    else u[d++]=h[j];
                }
                int x=look[OFFSET+p];
                if(mode){
                    if(!np[OFFSET+p])continue;
                    double c0=src[t].c;
                    if(add(u,n,a==1?c0:0,a==2?-.5*c0*(cov[v[0]]+cov[v[1]]):0))return 1;
                    continue;
                }
                if(!b && p)continue;
                if(b && x<0)continue;
                if(b)u[d++]=x;
                double z;
                if(a+b==4){
                    double den=1,q=0;
                    for(int j=0;j<e;j++){den*=cov[v[j]];q+=s[v[j]];}
                    z=-den*q/500.;
                }else if(a+b==3){
                    z=0;
                    for(int j=0;j<e;j++){
                        int l=v[(j+1)%e],y=(b?x:v[(j+2)%e]);
                        z+=2*cov[l]*(b?1:cov[y])*weight2(l,y,v[j]);
                    }
                }else if(a==2)z=g1*(cov[v[0]]+cov[v[1]]);
                else z=g0;
                if(add(u,d,0,src[t].c*z))return 1;
            }
        }
    }
    return 0;
}
static int sweep(const Term*src,int m,int n,int mode,int bits,int bucket,U k){
    count=0;shard=bucket;hashes=k;
    mask=((U)1<<bits)-1;dict=calloc(mask+1,sizeof(Rec));REQUIRE(dict);
    if(extract(src,m,n,mode)){
        free(dict);REQUIRE(k<128);
        REQUIRE(!sweep(src,m,n,mode,bits,bucket,k*2));
        REQUIRE(!sweep(src,m,n,mode,bits,bucket+k,k*2));
        return 0;
    }
    double tot=0,third=0;
    for(U j=0;j<=mask;j++)if(dict[j].key){
        byte h[7];int p=root;
        U y=dict[j].key-1;
        for(int i=n-1;i>=0;i--){h[i]=y&127;y>>=7;p-=w[h[i]];}
        double norm=norm2(h,n);
        double u=dict[j].u,v=dict[j].v;
        if(!mode){
            REQUIRE(!p);
            tot+=norm*v*v;
        }else{
            int x=look[OFFSET+p];
            double *b=pc[OFFSET+p];
            REQUIRE(x>=0||u==0);
            tot+=norm*(u*u*b[2]+2*u*v*b[1]+v*v*b[0]);
            if(u)third+=norm*tc[x]*u*u;
        }
    }
    free(dict);
    if(!mode){
        table[n][0]+=tot;
        counts[n][0]+=count;
    }else{
        table[n+2][2]+=tot*(n+1)*(n+2);
        counts[n+2][2]+=count;
        table[n+3][3]+=third*(n+1)*(n+2)*(n+3);
    }
    return 0;
}
API int calculate(const Term*src,int m,int bits,double*cost,U*stats){
    REQUIRE(sizeof(Term)==16 && bits>=15 && bits<=24);
    memset(counts,0,sizeof(counts));memset(table,0,sizeof(table));
    for(int t=0;t<m;t++){
        int n=src[t].n,p=0;
        REQUIRE(n>0 && n<=7);
        const byte*h=src[t].h;
        for(int i=0;i<n;i++){REQUIRE(h[i]<123 && (!i||h[i-1]<=h[i]));p+=w[h[i]];}
        REQUIRE(p==root);
        double z=src[t].c;
        table[n][1]+=norm2(h,n)*z*z;
    }
    for(int n=0;n<8;n++){
        REQUIRE(!sweep(src,m,n,0,n<3?16:n<4?19:bits,0,1));
        if(n<7)REQUIRE(!sweep(src,m,n,2,n<3?16:n<4?19:bits,0,1));
        fprintf(stderr,"n %d %llu %llu\n",n,(unsigned long long)counts[n][0],(unsigned long long)counts[n+2][2]);fflush(stderr);
    }
    memcpy(cost,table,sizeof(table));memcpy(stats,counts,sizeof(counts));
    return 0;
}
