/* Fixed point verification, using sorted-word and signed-row interfaces from the screen. */
#include "support.c"
typedef __int128 I;
typedef unsigned __int128 U128;
typedef int64_t L;
#define CHECK(z) do {if(!(z))return -__LINE__;}while(0)
#define T 1000000000000LL
#define DEN 1000000000000000000ULL
static L F2[M],F3[M*M],F4[M*M*M],A3[M*M],force;
static int Q[M];
static U128 sums[73][2];
static U factors[3][73];
static L vals[PIV+1];
static I accum[7959],err[7959];
static U counters[9];
static inline L norm64(L v){return v<0?-v:v;}
static inline U128 divup(U128 x,U128 m){return (x+m-1)/m;}
static inline U128 multiply(U128 x,U num,U den){
    return (x/den)*num+((x%den)*num)/den;
}
static inline U rt(U128 x){
    U y=(U)sqrt((double)x);
    while((U128)y*y>x)y--;
    while((U128)(y+1)*(y+1)<=x)y++;
    return y;
}
API int start(const int *rates,const u8 *h,int n,const L *val,L f,
              const u8 *keys,const L *y,int N0,const U *ratio){
    for(int i=0;i<M;i++){
        CHECK(rates[i]>=1487&&rates[i]<=41987&&(rates[i]-1487)%4500==0);
        Q[i]=rates[i];
    }
    CHECK(f>=-1000000000000000LL&&f<=1000000000000000LL);
    force=f;
    memset(low,0,sizeof(low));
    for(int i=0;i<N0;i++){
        U v=pack(keys+8*i);int j=find(v);CHECK(!low[j]);
        low[j]=v;vals[j]=y[i];
    }
    memset(accum,0,sizeof(accum));memset(err,0,sizeof(err));memset(counters,0,sizeof(counters));
    memcpy(factors,ratio,sizeof(factors));
    for(int i=0;i<3;i++)for(int j=0;j<=72;j++)CHECK(factors[i][j]<7*DEN);
    for(int i=0;i<n;i++){
        const u8 *H=h+5*i;
        CHECK(val[i]>=-T&&val[i]<=T);
        int d=H[4];CHECK(d>=2&&d<=4);
        L t=0,u=0;
        for(int j=0;j<d;j++){CHECK(H[j]<M);t+=Q[H[j]];u+=(L)Q[H[j]]*Q[H[j]];}
        if(d==2)F2[H[0]]=F2[H[1]]=val[i];
        if(d==3){
            for(int x=0;x<3;x++)for(int z=0;z<3;z++)if(x!=z){
                int p=POS(H[x],H[z]);F3[p]=val[i];
                A3[p]=t*(t-22087)-2*u;
            }
        }
        if(d==4)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)
            for(int c=0;c<4;c++)if(c!=a&&c!=b)F4[POS3(H[a],H[b],H[c])]=val[i];
    }
    return 0;
}
static inline L cube(int a,int b){return (L)(((I)A3[a]*F3[b])/12500000);}
static inline L eval(const u8 *H,int d,L total,int *hits){
    L y=0;int m=0;int (*s)[8]=subm[d-6];int count=subs[d-6];
    if(d==6){
        for(int i=1;i<6;i++)for(int j=0;j<i;j++)if(H[i]+H[j]==122){
            u8 w[4];
            for(int a=0,k=0;a<6;a++)if(a!=i&&a!=j)w[k++]=H[a];
            L t=Q[H[i]]+Q[H[j]];
            y+=(L)((I)t*F4[POS3(w[0],w[1],w[2])]*force/500000000000000000LL)
                -(total-t)*F2[H[i]]/500;
            m++;
        }
    }
    for(int l=0;l<count;l++){
        int *v=s[l];
        int i=H[v[0]],j=H[v[1]],k=H[v[2]],p=K[i]+K[j]+K[k];
        if(d==8)p+=K[H[v[3]]];
        if((d>=7&&p)||(d==6&&idx[p+O]<0))continue;
        int left=d==8?4:3;
        int a=H[v[left]],b=H[v[left+1]],c=H[v[left+2]];
        L t=Q[i]+Q[j]+Q[k];
        if(d==6){
            int x=idx[p+O];
            y-=(t*F4[POS3(a,b,c)]+(total-t)*F4[POS3(i,j,k)])/Q[x];
            if(!p)y+=cube(POS(i,j),POS(a,b))+cube(POS(a,b),POS(i,j));
            m+=2;
        }else if(d==7){
            y+=(L)((I)A3[POS(i,j)]*F4[POS3(a,b,c)]/12500000)-(total-t)*F3[POS(i,j)]/500;
            m++;
        }else{
            t+=Q[H[v[3]]];
            y-=(t*F4[POS3(a,b,c)]+(total-t)*F4[POS3(i,j,k)])/500;
            m+=2;
        }
    }
    *hits=m;
    return y;
}
static inline U128 sqbase(const u8 *h,int d,L val){
    U128 x=(U128)val*val;
    // One floor each leg. Rounding losses sum to less than 2.
    for(int j=0;j<d;j++)x=(x*500)/Q[h[j]];
    return x;
}
static int mult(const u8 *H,int d){
    int m=1;
    for(int i=1;i<d;i++){
        int t=1;
        for(int j=i-1;j>=0&&H[i]==H[j];j--)t++;
        m*=t;
    }
    return m;
}
API int reduce(int d,int left,const u8 *I0,int n,const u8 *J,const int *offset,U128 *out){
    memset(sums,0,sizeof(sums));
    CHECK(d>=6&&d<=8);
    for(int i=0;i<n;i++){
        u8 H[8];memcpy(H,I0+left*i,left);
        int o=offset[3*i+2],m0=mult(H,left);
        CHECK(o>=1&&o<=48);
        for(int j=offset[3*i];j<offset[3*i+1];j++){
            memcpy(H+left,J+(d-left)*j,d-left);
            int total=0;
            for(int x=0;x<d;x++)total+=Q[H[x]];
            int hh=(total-1487*d)/4500,hits;
            L r=norm64(eval(H,d,total,&hits));
            CHECK(r<100000000000000000LL&&hits>=1&&hh<=72&&hh%2==0);
            U den=hits*m0*mult(H+left,d-left);
            U128 lo=sqbase(H,d,r<200?0:r-200)*o/den;
            U128 hi=divup((sqbase(H,d,r+200)+2)*o,den);
            CHECK(!__builtin_add_overflow(sums[hh][0],lo,&sums[hh][0]));
            CHECK(!__builtin_add_overflow(sums[hh][1],hi,&sums[hh][1]));
        }
    }
    memcpy(out,sums,sizeof(sums));
    return 0;
}
API int addrows(const u8 *rows,int count){
    for(int i=0;i<count;i++){
        const u8 *y=rows+32*i;
        int z=y[0],n=z;
        if(n>8)continue;
        while(n<9&&y[1+n-z])n++;
        if(n>8)continue;
        L ci,entry;
        memcpy(&ci,y+16,8);memcpy(&entry,y+24,8);
        CHECK(ci&&norm64(ci)<=7959&&norm64(entry)<((L)1<<55));
        int col=norm64(ci)-1;
        L val,w;
        if(n<=5){
            U h=pack(y);int p=find(h);
            CHECK(low[p]==h);
            val=vals[p];w=1;
        }else{
            u8 H[8];memset(H,61,sizeof(H));
            int total=z*1487;
            for(int j=z;j<n;j++){
                H[j]=y[1+j-z]-1;
                CHECK(H[j]<M&&H[j]!=61);
                total+=Q[H[j]];
            }
            CHECK((total>72000)==(ci<0));
            int hits=0;
            L v=eval(H,n,total,&hits);
            if(!hits)continue;
            int kin=(total-1487*n)/4500;
            CHECK(kin%2==0&&kin<=72);
            U ratio=factors[n-6][kin];
            U o=(U)orbit(H,n),den=mult(H,n);
            L x=norm64(v);
            CHECK(x<100000000000000000LL&&o>=1&&o<=48);
            U128 l=sqbase(H,n,x<200?0:x-200)*o/den;
            U128 u=divup((sqbase(H,n,x+200)+2)*o,den);
            CHECK(u<((U128)1<<122));
            L below=(L)rt(multiply(l,ratio,DEN));
            L above=(L)rt(multiply(u,ratio+1,DEN)+1)+1;
            CHECK(above>=below&&above<((L)1<<58));
            if(x<=200){val=0;w=above;}
            else{val=((v>0)==(ci<0))?below:-below;w=above-below;}
        }
        CHECK(!__builtin_add_overflow(accum[col],(I)val*entry,&accum[col]));
        CHECK(!__builtin_add_overflow(err[col],(I)w*(norm64(entry)+1)+norm64(val),&err[col]));
        counters[n]++;
    }
    return 0;
}
API void finish(I *c,I *e,U *n){
    memcpy(c,accum,sizeof(accum));memcpy(e,err,sizeof(err));memcpy(n,counters,sizeof(counters));
}
