/* Exact dyadic intervals. Reuse ONLY the word catalogue and orbit operations. */
#include "../density_phase_current/graph.c"
typedef struct { I z,r; } Ball;
static int ord[MAXN],images[MAXN],branch[7][7];
static int64_t c0,c1;
static Ball *acc;
static I plusI(I x,I y){
    I a;if(__builtin_add_overflow(x,y,&a))abort();return a;
}
static I multI(I x,I y){
    I a;if(__builtin_mul_overflow(x,y,&a))abort();return a;
}
static I absI(I x){return x>=0?x:multI(x,-1);}
static inline Ball sum2(Ball a,Ball b){return (Ball){plusI(a.z,b.z),plusI(a.r,b.r)};}
static inline Ball ratio(Ball a,I b,I d){
    if(d<=0||a.r<0)abort();
    I z=multI(a.z,b);
    I r=multI(a.r,absI(b));
    return (Ball){z/d,plusI(plusI(r,d-1)/d,z%d!=0)};
}
static inline Ball calibrated(Ball a,int64_t b){
    I f=(I)1<<60;
    Ball t=ratio(a,b,f);
    I e=plusI(absI(a.z),a.r);
    t.r=plusI(t.r,plusI(e,f-1)/f);
    return t;
}
static inline Ball divq(Ball a,int k){return ratio(a,500,s[k]);}
static inline int beta(int a,int b,int j){return s[a]+s[b]-s[j]-22087;}
static U key0(byte*A,int n,int *st){
    if(!n){*st=48;return 0;}
    return minimum(A,n,st)|((U)n<<56);
}
static int pos(byte*A,int n){
    if(!n)return count;
    int st;
    int i=slot(words,key0(A,n,&st))->pos-1;
    if(i<0||i>=count||ord[i]!=n)abort();
    return i;
}
static int walk(int row,int mask,Ball*X,Ball*Y,int step){
    byte *H=rows[row],P[4],B[7];
    int len=ord[row],m=0,n=0,leader=1,sum=0,st;
    for(int i=0;i<len;i++){
        if(mask>>i&1){
            if(i>0&&H[i]==H[i-1]&&!(mask>>(i-1)&1))leader=0;
            P[m++]=H[i];sum+=w[H[i]];
        }else B[n++]=H[i];
    }
    /* A degree-preserving exchange has an arbitrary old pair. */
    if(m==2){
        U key=key0(B,n,&st);Lookup *ctx=slot(context,key);
        if(!step){
            if(!ctx->pos){ctx->key=key;ctx->pos=++nc;REQUIRE(nc<HCAP/2);}
            int t=ctx->pos-1;
            Ball h=sum2(divq(X[row],P[0]),divq(X[row],P[1]));
            acc[t]=sum2(acc[t],h);
        }else if(leader){
            REQUIRE(ctx->pos>0&&st>0&&48%st==0);
            Ball h=ratio(acc[ctx->pos-1],-images[row],(48/st)*(P[0]==P[1]?2:1));
            Y[row]=sum2(Y[row],h);
            branch[len][len]++;
        }
    }
    if(step)return 0;
    /* No free legs: the differentiated leg can be any labeled member of P. */
    if(sum==0){
        int j=pos(B,n);Ball c={0,0};
        for(int a=0;a<m;a++){
            Ball h=X[row];
            for(int b=0;b<m;b++)if(a!=b)h=divq(h,P[b]);
            if(m==1)h=calibrated(h,c0);
            if(m==2)h=calibrated(h,c1);
            if(m==3)h=ratio(h,2*beta(P[(a+1)%3],P[(a+2)%3],P[a]),50000);
            if(m==4)h=ratio(h,-1,1);
            c=sum2(c,h);
        }
        Y[j]=sum2(Y[j],c);
        branch[len][n]++;
    }
    if(m<2||m>3)return 0;
    int k=look[OFFSET+sum];if(k<0)return 0;
    int mult=1;
    for(int a=0;a<n;a++)mult+=B[a]==k;
    B[n]=k;
    int l=pos(B,n+1);
    /* One free leg: a labeled downward vertex. */
    for(int a=0;a<m;a++){
        Ball h=X[row];
        for(int b=0;b<m;b++)if(a!=b)h=divq(h,P[b]);
        if(m==2)h=ratio(h,2*beta(P[1-a],k,P[a]),50000);
        else h=ratio(h,-1,1);
        Y[l]=sum2(Y[l],h);
    }
    branch[len][n+1]++;
    /* Reverse the insertion, selecting the newborn multiset only once. */
    if(leader){
        int copies=P[0]==P[1]?2:1;
        if(m==3&&P[1]==P[2])copies*=P[0]==P[2]?3:2;
        Ball h=ratio(X[l],mult*images[row],images[l]*copies);
        if(m==2)h=ratio(h,2*beta(P[0],P[1],k),50000);
        else h=ratio(h,-1,1);
        Y[row]=sum2(Y[row],h);
        branch[n+1][len]++;
    }
    return 0;
}
API int certified(Ball*X,Ball*Y,byte*data,int64_t bias,int64_t lin,
                  int*out,int*orbit_order){
    c0=bias;c1=lin;
    acc=calloc(HCAP/2,sizeof(Ball));REQUIRE(acc);
    memset(context,0,sizeof(context));nc=0;
    memset(branch,0,sizeof(branch));
    for(int i=0;i<count;i++){
        int st,n=i<low?data[8*i+7]:6;
        REQUIRE(n>0&&n<=6&&X[i].r>=0);
        REQUIRE(minimum(rows[i],n,&st)==pack(rows[i],n)&&st>0&&48%st==0);
        ord[i]=n;images[i]=orbit_order[i]=48/st;
        int rate=0,charge=0;
        for(int j=0;j<n;j++){rate+=s[rows[i][j]];charge+=w[rows[i][j]];}
        REQUIRE(!charge);
        Y[i]=sum2(ratio(X[i],-rate,500),ratio(calibrated(X[i],c1),n,1));
        branch[n][n]++;
    }
    Y[count]=(Ball){0,0};
    for(int step=0;step<=1;step++){
        for(int i=0;i<count;i++)for(int b=1;b<(1<<ord[i]);b++){
            int d=__builtin_popcount(b);
            if(step?d!=2:d>4)continue;
            int rc=walk(i,b,X,Y,step);if(rc)return rc;
        }
    }
    free(acc);memcpy(out,branch,sizeof(branch));return nc;
}
