#include "index.c"
typedef struct { int x,y; uint16_t a,b,ix;} P;
typedef struct { int x; uint16_t e,t;} T;
typedef struct { I x,e; } Pair;
static inline void enter(Cell*dest,int wt,I x,I y,I a,I b) {
    dest->x+=(W)wt*x*y;
    dest->e+=(W)wt*(llabs(x)*b+(llabs(y)+b)*a);
}
static inline void put3(P*p,int i,int d,int ix){
    assert(e[0][d][i]<65536&&e[1][d][i]<65536&&ix<65536);
    *p=(P){v[0][d][i],v[1][d][i],e[0][d][i],e[1][d][i],ix};
}
static void sparse(int j,int r){
    int d=j+r,b=7-j+r,N=C[122+r][r];
    ALLOC(off,N+1,int);
    int num=n[d]*C[d][r];assert(num<110000);
    ALLOC(a,num,P);
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n[d];i++){
            const U*h=H[d]+d*i;
            for(int w=0;w<(r?d:1);w++){
                int t=r?h[w]:0;
                if(!pass){off[t]++;continue;}
                U x[3]={0,0,0};int k=0;
                for(int u=d-1;u>=0;u--)if(!r||w!=u)x[k++]=122-h[u];
                int idx=0;
                if(j==1)idx=x[0];
                if(j==2)idx=x[0]*128+x[1];
                if(j==3)idx=pos[code(x,3)];
                put3(&a[--off[t]],i,d,idx);
            }
        }
        if(!pass){
            for(int t=1;t<=N;t++)off[t]+=off[t-1];
            assert(off[N]==num);
        }
    }
    I steps=0;
    for(int i=0;i<n[b];i++){
        const U*h=H[b]+b*i;
        int wt=weight(h,b);if(!wt)continue;
        for(int w=0;w<(r?b:1);w++){
            int t=r?h[w]:0,m=begin3[M+(r?mom[t]:0)];
            U y[6];int k=0;
            for(int u=0;u<b;u++)if(!r||w!=u)y[k++]=h[u];
            for(int l=off[t];l<off[t+1];l++){
                P z=a[l];
                U g0,g1,g2;
                if(j==3){U*g=tri[m+z.ix];g0=g[0];g1=g[1];g2=g[2];}
                else if(j==2){g0=y[4];g1=z.ix>>7;g2=z.ix%128;CMP(g0,g1);CMP(g1,g2);}
                else{g0=y[4];g1=y[5];g2=z.ix;CMP(g1,g2);CMP(g0,g1);}
                int j0=orbit(y[0],y[1],y[2],y[3],g0,g1,g2);
                enter(result[0]+j0,2*wt,z.x,v[0][b][i],z.a,e[0][b][i]);
                enter(result[1]+j0,2*wt,z.y,v[1][b][i],z.b,e[1][b][i]);
                steps++;
            }
        }
    }
    fprintf(stderr,"small %d %d %lld\n",j,r,(long long)steps);fflush(stderr);
    free(a);free(off);
}
static void coupled(void){
    int N=C[124][2],L=C[126][4];
    ALLOC(row,N+1,int);ALLOC(a,n[5]*10,P);
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n[5];i++){
            const U*h=H[5]+5*i;
            for(int u=0;u<5;u++)for(int l=u+1;l<5;l++){
                int t=C[h[u]][1]+C[h[l]+1][2];
                if(!pass){row[t]++;continue;}
                U x[3];int k=0;
                for(int y=4;y>=0;y--)if(y!=u&&y!=l)x[k++]=122-h[y];
                put3(&a[--row[t]],i,5,pos[code(x,3)]);
            }
        }
        if(!pass){
            for(int t=1;t<=N;t++)row[t]+=row[t-1];
            assert(row[N]==n[5]*10);
        }
    }
    I v5=0,v6=0;
    for(int i=0;i<n[5];i++)for(int u=0;u<2;u++){
        I z=llabs(v[u][5][i])+e[u][5][i];if(z>v5)v5=z;
    }
    ALLOC(weight4,L,U);
    ALLOC(off,L+1,int);
    for(int u=0;u<123;u++)for(int i=u;i<123;i++)for(int k=i;k<123;k++)for(int l=k;l<123;l++){
        U h[4]={u,i,k,l};
        weight4[code(h,4)]=weight(h,4);
    }
    int m2[8000];
    for(int i=0;i<123;i++)for(int j=i;j<123;j++)m2[i+C[j+1][2]]=1+(i==j);
    T*terms=NULL;
    for(int pass=0;pass<=1;pass++){
        for(int i=0;i<n[6];i++){
            const U*h=H[6]+6*i;
            I z=llabs(v[0][6][i])+e[0][6][i];
            if(z>v6)v6=z;
            assert(e[0][6][i]<65536);
            for(int u=0;u<6;u++)for(int l=u+1;l<6;l++){
                U x[4];int k=0;
                for(int y=0;y<6;y++)if(y!=u&&y!=l)x[k++]=h[y];
                int w=code(x,4);if(!weight4[w])continue;
                if(!pass)off[w]++;
                else terms[--off[w]]=(T){v[0][6][i],e[0][6][i],h[u]+C[h[l]+1][2]};
            }
        }
        if(!pass){
            for(int i=1;i<=L;i++)off[i]+=off[i-1];
            assert(off[L]<12500000);
            terms=calloc(off[L],sizeof(T));assert(terms);
        }
    }
    // For fixed B,C at most 62 possible unordered pairs T with a given sum.
    assert(2*(W)v5*v6*62*15*10<=INT64_MAX);
    Pair plus[1600]={{0}},minus[1600]={{0}};
    I steps=0,slots=0;
    for(int i=0;i<123;i++)for(int j=i;j<123;j++)for(int k=j;k<123;k++)for(int l=k;l<123;l++){
        U h[4]={i,j,k,l};int z=code(h,4);
        if(off[z]==off[z+1])continue;
        for(int y=off[z];y<off[z+1];y++){
            T v=terms[y];
            int t=v.t;
            I m=m2[t],X=m*v.x,E=m*v.e,A=llabs(X)+E;
            for(int q=row[t];q<row[t+1];q++){
                P p=a[q];
                Pair*r=plus+p.ix,*s=minus+p.ix;
                r->x+=X*p.x;r->e+=A*p.a+E*llabs(p.x);
                s->x+=X*p.y;s->e+=A*p.b+E*llabs(p.y);
            }
            steps+=row[t+1]-row[t];
        }
        int p=M-mom[i]-mom[j]-mom[k]-mom[l];
        assert(p>=0&&p<=22000);
        int first=begin3[p],wt=2*weight4[z];
        for(int q=0;q<begin3[p+1]-first;q++){
            Pair x=plus[q],y=minus[q];
            if(!(x.x||x.e||y.x||y.e))continue;
            U*w=tri[first+q];
            int r=orbit(i,j,k,l,w[0],w[1],w[2]);
            result[0][r].x+=(W)wt*x.x;result[0][r].e+=(W)wt*x.e;
            result[1][r].x+=(W)wt*y.x;result[1][r].e+=(W)wt*y.e;
            plus[q]=minus[q]=(Pair){0,0};slots++;
        }
    }
    fprintf(stderr,"products %lld to %lld\n",(long long)steps,(long long)slots);fflush(stderr);
    free(row);free(a);free(off);free(weight4);free(terms);
}
static int find7(int d,U*r) {
    int a=0,b=n[d];
    while(a<b){
        int j=(a+b)/2;
        int t=memcmp(H[d]+d*j,r,d);
        if(!t)return j;
        if(t<0)a=j+1;else b=j;
    }
    return -1;
}
int rank7(const int*counts,const U**words,const int**Vs,const int**Es,void*out){
    result[0]=out;result[1]=result[0]+norb;
    for(int d=1;d<=6;d++){
        H[d]=words[d];n[d]=counts[d];assert(n[d]>0&&n[d]<2700000);
        for(int j=0;j<2;j++){v[j][d]=Vs[7*j+d];e[j][d]=Es[7*j+d];}
        int check=0;
        for(int i=0;i<n[d];i++){
            const U*h=H[d]+d*i;
            int s=0;
            for(int t=0;t<d;t++){assert(h[t]<123);s+=mom[h[t]];}
            assert(!s&&(!i||memcmp(h-d,h,d)<0));
            for(int u=0;u<2;u++)assert(abs(v[u][d][i])<500000000&&e[u][d][i]>=0&&e[u][d][i]<1000000);
            if(d==6)assert(v[0][d][i]==v[1][d][i]&&e[0][d][i]==e[1][d][i]);
            int w=weight(h,d);
            if(!w)continue;
            check+=w;
            for(int g=1;g<4;g++){
                U a[6];transform(h,a,d,g);
                int r=find7(d,a);assert(r>=0);
                for(int u=0;u<2;u++)assert(v[u][d][i]==v[u][d][r]&&e[u][d][i]==e[u][d][r]);
            }
        }
        assert(check==n[d]);
    }
    sparse(1,0);sparse(2,0);sparse(2,1);sparse(3,0);sparse(3,1);
    coupled();
    return 0;
}
int measure(const void*out,U*labels,U*counts,void*totals){
    typedef __uint128_t A;
    memcpy(labels,basis7,7*norb);memcpy(counts,mult7,norb);
    const Cell*r=out;
    A *D=totals;
    for(int i=0;i<norb;i++){
        U*w=basis7+7*i;
        int q=0;
        for(int t=0;t<7;t++){
            int x=(mom[w[t]]+16)%32;if(x<0)x+=32;x-=16;
            int y=(mom[w[t]]-x)/32;
            int z=(y+16)%32;if(z<0)z+=32;z-=16;
            y=(y-z)/32;
            q+=x*x+y*y+z*z;
        }
        assert(q>=0&&q<=63&&q%2==0);
        for(int j=0;j<2;j++){
            Cell c=r[i+j*norb];
            A v=(c.x<0?-c.x:c.x)+c.e;
            A f=(48/mult7[i])*fact(w,7);
            A t,u;
            assert(!__builtin_mul_overflow(v,v,&t));
            assert(!__builtin_mul_overflow(t,f,&u));
            assert(!__builtin_add_overflow(D[q+64*j],u,D+q+64*j));
        }
    }
    return norb;
}
