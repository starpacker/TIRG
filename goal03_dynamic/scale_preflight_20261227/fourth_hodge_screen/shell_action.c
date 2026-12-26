/* Symmetrized product K.C + H.P, in unwhitened physical coordinates.
   Integer grid 2^52 for input and accumulated derivatives, 2^104 for masses. */
#include "/tmp/tirg-active/goal03_dynamic/density_oct/basis.c"
typedef int64_t L;
enum {B3=325500,B4=10334625,NB=2048};
#define GRID ((L)1<<52)
static L *C0,*K0,*P0,*A0,H0[123][123];
static int code[5][123],off[5],coord[SIZE],fac[]={1,1,2,6,24,120,720,5040};
static I bins[7][7][NB];
static L seen[8][2];
typedef struct {byte n,H[5],pad[2];L p,c,K[5][5],h[5][5],a[5];} Entry;
static int choose(int n,int k){
    if(n<k)return 0;
    int a=1;
    for(int i=1;i<=k;i++)a=a*(n+1-i)/i;
    return a;
}
static inline int rank4(byte*z,int n){
    for(int j=1;j<n;j++){
        byte v=z[j];int k=j;
        while(k&&z[k-1]>v){z[k]=z[k-1];k--;}
        z[k]=v;
    }
    int x=off[n];
    for(int i=0;i<n;i++)x+=code[i][z[i]];
    return x;
}
API int prepare(int count,Entry*src,int*labels){
    REQUIRE(sizeof(Entry)==464);
    for(int j=0;j<5;j++){
        off[j]=j?off[j-1]+choose(121+j,j-1):0;
        for(int i=0;i<123;i++)code[j][i]=choose(i+j,j+1);
    }
    REQUIRE(off[4]==B3 && B3+choose(126,4)==B4);
    C0=calloc(B4,sizeof(L));A0=calloc(B4,sizeof(L));K0=calloc(B3*123,sizeof(L));P0=calloc(B4,sizeof(L));
    REQUIRE(C0&&K0&&P0&&A0);
    memcpy(coord,labels,sizeof(coord));
    for(int u=0;u<count;u++){
        Entry*e=src+u;int n=e->n;
        REQUIRE(n>=1&&n<=5);
        for(int r=0;r<48;r++){
            byte h[5];
            for(int i=0;i<n;i++)h[i]=action[r][e->H[i]];
            for(int i=0;i<n;i++){
                int k=122-h[i];byte x[5];int t=0;
                for(int j=0;j<n;j++)if(j!=i)x[t++]=h[j];
                int a=rank4(x,t);
                REQUIRE(a<B4 && (!P0[a]||P0[a]==e->p));
                P0[a]=e->p;
                C0[a]=e->c; REQUIRE(!A0[a]||A0[a]==e->a[i]); A0[a]=e->a[i];
                for(int j=0;j<n;j++)if(j!=i){
                    t=0;
                    for(int l=0;l<n;l++)if(l!=i&&l!=j)x[t++]=h[l];
                    a=rank4(x,t);
                    REQUIRE(a<B3);
                    L *loc=K0+B3*k+a;
                    REQUIRE(!*loc||*loc==e->K[i][j]);*loc=e->K[i][j];
                    if(n==3)H0[k][x[0]]=e->h[i][j];
                }
            }
        }
    }
    return 0;
}
API int release(void){free(C0);free(K0);free(P0);free(A0);return 0;}
static inline L rounded(L a,L b,const byte*slots,int r){
    I x=(I)a*b/GRID;
    for(int i=0;i<r;i++)x=x*500/s[slots[i]];
    return (L)x;
}
static int deriv(int k,const byte*leg,int d,I*sum,L*err){
    I y=0;L e=0; if(d<=4){byte u[4];for(int j=0;j<d;j++)u[j]=leg[j]; y-=A0[rank4(u,d)];}
    for(int mask=0;mask<(1<<d);mask++){
        int m=__builtin_popcount(mask),n=d-m;
        if(m>4||n>3)continue;
        byte l[4],r[3];int il=0,ir=0;
        for(int i=0;i<d;i++){
            if(mask>>i&1)l[il++]=leg[i];
            else r[ir++]=leg[i];
        }
        for(int a=0;a<=3;a++){
            int u=m+a,v=n+a;
            int KC=u<=4&&v<=3,HP=u<=4&&v==1,PK=0;
            if(!KC&&!HP)continue;
            int end=1;
            for(int j=0;j<a;j++)end*=123;
            int c=fac[u]*fac[v]/fac[a];
            e+=(L)c*end*(KC+HP+PK)*12;
            for(int id=0;id<end;id++){
                byte x[4],z[3],p[3];int j0=id;
                for(int i=0;i<m;i++)x[i]=l[i];
                for(int i=0;i<n;i++)z[i]=r[i];
                for(int i=0;i<a;i++){
                    x[m+i]=p[i]=j0%123;z[n+i]=122-p[i];j0/=123;
                }
                int X=rank4(x,u),Z=rank4(z,v);
                if(KC)y+=(I)c*rounded(C0[X],K0[k*B3+Z],p,a);
                if(HP)y+=(I)c*rounded(P0[X],H0[k][z[0]],p,a);
            }
        }
    }
    *sum=y;*err=e;
    return 0;
}
API int inspect(int k,const byte*h,int d,L*out){
    I z;L e;int a=deriv(k,h,d,&z,&e);REQUIRE(!a&&z>-((I)1<<60)&&z<((I)1<<60));
    out[0]=(L)z;out[1]=e;return 0;
}

static I PB[7][7][NB],TB[7][7][NB],SB[10][7][NB]; static int current_shell;
/* All inputs are d! times an ordered Wick coefficient on the 2^52 grid. */
static int massadd(const byte*t,int d,int size,I x,int kind){
 I m=x*x*size;
 int div=fac[d];
 for(int j=0,b=1;j<d;j++){
  b=j&&t[j]==t[j-1]?b+1:1;div*=b;
  int q=s[t[j]];m=m/q*500+(m%q*500+q-1)/q;
 }
 m=(m+div-1)/div;
 int sums[64]={0};byte lens[64]={0};
 for(int j=0;j<(1<<d);j++){
  if(j){int p=j&(j-1);sums[j]=sums[p]+w[t[__builtin_ctz(j)]];lens[j]=lens[p]+1;}
  int g=coord[OFFSET+sums[j]];REQUIRE(g>=0&&g<NB);
  I *cell=kind==0?&bins[d][lens[j]][g]:kind==1?&PB[d][lens[j]][g]:&TB[d][lens[j]][g];
  REQUIRE(*cell<((I)1<<124));*cell+=m; if(kind==2){I *sc=&SB[current_shell][lens[j]][g];REQUIRE(*sc<((I)1<<124));*sc+=m;}
 }
 return 0;
}
static int collect(byte*h,int n,int size){
 int d=n-1;seen[n][0]++;seen[n][1]+=size;
 I r[7]={0};L e[7]={0};
 I numerator=0,errsum=0;int qsum=0;
 for(int i=0;i<n;i++){
  if(i&&h[i]==h[i-1]){r[i]=r[i-1];e[i]=e[i-1];}
  else{
   byte t[7];int j0=0;for(int j=0;j<n;j++)if(j!=i)t[j0++]=h[j];
   int rc=deriv(122-h[i],t,d,&r[i],&e[i]);REQUIRE(!rc);
  }
  qsum+=s[h[i]];numerator+=r[i]*s[h[i]];errsum+=(I)e[i]*s[h[i]];
 }
 I p0=((numerator<0?-numerator:numerator)+errsum+qsum-1)/qsum;
 for(int i=0;i<n;i++){
  if(i&&h[i]==h[i-1])continue;
  byte t[7];int j0=0;for(int j=0;j<n;j++)if(j!=i)t[j0++]=h[j];
  I x=(r[i]<0?-r[i]:r[i])+e[i];REQUIRE(x<((I)1<<58));
  int rc=massadd(t,d,size,x,0);if(rc)return rc;
  rc=massadd(t,d,size,p0,1);if(rc)return rc;
  for(int j=0;j<n;j++){
   if(h[j]==h[i]||(j&&h[j]==h[j-1]))continue;
   I z=r[i]-r[j];z=(z<0?-z:z)+e[i]+e[j];
   z=(z*500+qsum-1)/qsum;
   j0=0;for(int l=0;l<n;l++)if(l!=i&&l!=j)t[j0++]=h[l];
   current_shell=(s[h[j]]-1487)/4500; REQUIRE(current_shell>=0&&current_shell<10&&s[h[j]]==1487+4500*current_shell); rc=massadd(t,d-1,size,z,2);if(rc)return rc;
  }
 }
 return 0;
}
API int aux(int d,I*pb,I*tb){
 REQUIRE(d>=1&&d<=6);
 memcpy(pb,PB[d],sizeof(PB[0]));memcpy(tb,TB[d-1],sizeof(TB[0]));return 0;
}
static int enumerate(byte*h,int n,int j,int sum){
    if(j==n-2){
        int p=OFFSET-sum;
        for(int i=0;i<np[p];i++){
            if(j&&pa[p][i]<h[j-1])continue;
            h[j]=pa[p][i];h[j+1]=pb[p][i];
            int st;
            if(minimum(h,n,&st)==pack(h,n)){
                REQUIRE(st&&48%st==0);
                int v=collect(h,n,48/st);if(v)return v;
            }
        }
        return 0;
    }
    for(int a=j?h[j-1]:0;a<123;a++){
        if(j?first[a]<h[0]:first[a]!=a)continue;
        h[j]=a;int st;
        if(minimum(h,j+1,&st)==pack(h,j+1)){
            int rc=enumerate(h,n,j+1,sum+w[a]);if(rc)return rc;
        }
    }
    return 0;
}
API int run(int n,I*dst,L*counts){
    REQUIRE(n>=1&&n<=7);
    byte h[7]={61};int r=n==1?collect(h,1,1):enumerate(h,n,0,0);
    if(r)return r;
    memcpy(dst,bins[n-1],sizeof(bins[0]));memcpy(counts,seen[n],16);
    return 0;
}
API int extract_shells(I*o){memcpy(o,SB,sizeof(SB));memset(SB,0,sizeof(SB));return 0;}
