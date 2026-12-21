/* Exact common denominators for the four proposed corrections.
   Use only setup() and the word and orbit tables of the old degree-six graph. */
#include "../density_phase_current/graph.c"
typedef int64_t Z;
typedef struct {byte h[8]; Z v[4]; int err,mo;} Kept;
static Kept *kept;
static Z *trial,*stats;
static int degree,nkept;
static I *bins;
static int choose[18][10],mark[123],radius2[123];
static int compute(byte*h){
    int st,n=degree;
    if(minimum(h,n,&st)!=pack(h,n))return 0;
    REQUIRE(st&&48%st==0);
    int orbit=48/st,jj=0,mo=orbit;
    I z[4]={0};
    int err=0;
    for(int i=0,b=0;i<n;i++){
        b=i&&h[i]==h[i-1]?b+1:1;
        mo*=b;jj+=radius2[h[i]];
        if(b!=1)continue;
        int x=h[i];
        for(int j=i+1;j<n;j++){
            if(j>i+1&&h[j]==h[j-1])continue;
            int y=h[j];
            for(int k=n==7?-1:j+1;k<n;k=k<0?j+1:k+1){
                if(k>j+1&&h[k]==h[k-1])continue;
                int p=OFFSET+w[x]+w[y]+(k<0?0:w[h[k]]);
                REQUIRE(p>=0&&p<SIZE);
                int a=look[p];
                if(a<0)continue;
                byte word[6];
                int r=0,m=1;
                for(int t=0;t<n;t++)if(t!=i&&t!=j&&t!=k){
                    word[r++]=h[t];m+=h[t]==a;
                }
                word[r++]=a;
                int pos=slot(words,minimum(word,r,&st)|((U)r<<56))->pos-1;
                REQUIRE(pos>=0&&pos<count&&m<=6&&st>0&&(int)orp[pos]*st==48);
                /* Physical pair = (-206+45*(|x|^2+|y|^2-|a|^2))/500. */
                int factor=k<0?(x==y?1:2)*(-206+45*(radius2[x]+radius2[y]-radius2[a]))*6:
                              -(x==h[k]?500:(x==y||y==h[k]?1500:3000));
                factor*=m*st;
                REQUIRE(abs(factor)<4000000);
                err+=abs(factor);
                for(int l=0;l<4;l++)z[l]+=(I)factor*trial[4*pos+l];
            }
        }
    }
    REQUIRE(!(jj%2));
    if(jj<=(n==7?20:18)){
        REQUIRE(nkept<50000);
        Kept *row=kept+nkept++;
        memcpy(row->h,h,n);
        row->mo=mo;row->err=err;
        for(int l=0;l<4;l++){
            REQUIRE(z[l]>-((I)1<<83)&&z[l]<((I)1<<83));
            row->v[l]=(Z)(z[l]/((I)1<<23));
        }
    }else{
        int idx[8],b=0;
        for(int i=0;i<n;i++){
            int j=i,x=mark[h[i]];
            while(j&&idx[j-1]>x){idx[j]=idx[j-1];j--;}
            idx[j]=x;
        }
        for(int i=0;i<n;i++)b+=choose[idx[i]+i][i+1];
        REQUIRE(b>=0&&b<16384);
        for(int l=0;l<4;l++){
            I a=z[l]>=0?z[l]:-z[l];
            I u=(a+err+144000-1)/144000;
            REQUIRE(u<((I)1<<61));
            I t;
            REQUIRE(!__builtin_mul_overflow(u*u,(I)mo,&t));
            REQUIRE(!__builtin_add_overflow(bins[4*b+l],t,&bins[4*b+l]));
        }
    }
    stats[0]++;stats[1]+=orbit;
    return 0;
}
static int descend(byte*h,int k,int sum){
    if(k==degree-2){
        int p=OFFSET-sum;
        for(int j=0;j<np[p];j++){
            if(pa[p][j]<h[k-1])continue;
            h[k]=pa[p][j];h[k+1]=pb[p][j];
            int rc=compute(h);if(rc)return rc;
        }
        return 0;
    }
    for(int i=k?h[k-1]:0;i<123;i++){
        if(k?first[i]<h[0]:first[i]!=i)continue;
        h[k]=i;int st;
        if(pack(h,k+1)==minimum(h,k+1,&st)){int rc=descend(h,k+1,sum+w[i]);if(rc)return rc;}
    }
    return 0;
}
API int allrows(int n,Z*x,I*y,Kept*z,Z*v){
    REQUIRE(n==7||n==8);
    REQUIRE(sizeof(Kept)==48);
    degree=n;nkept=0;trial=x;bins=y;kept=z;stats=v;
    for(int i=0;i<123;i++){
        int t=(s[i]-1487)/4500;
        REQUIRE(t>=0&&t<=9&&t!=7&&t*4500+1487==s[i]);
        radius2[i]=t;mark[i]=t-(t>=8);
    }
    for(int i=0;i<18;i++){
        choose[i][0]=1;
        for(int j=1;j<=i&&j<=9;j++)choose[i][j]=choose[i-1][j]+choose[i-1][j-1];
    }
    byte h[8];
    int rc=descend(h,0,0);
    return rc?rc:nkept;
}
