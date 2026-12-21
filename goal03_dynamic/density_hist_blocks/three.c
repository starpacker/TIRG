#include "../density_hist_gram/gram.c"
/* Triple pair orbit values at all 12 camera orientations. */
#define WIDTH 216
typedef struct {
    int *off,*head,*next;
    U *mult,*tags;
    uint32_t *rows;
} Dataset;
typedef struct {int i,j,w;} Rep;
static Dataset ds[7];
static int tags3[123],par3[321000];
static U left[12];
static int *table3[22001];
static int tab3[321000];
void init3(const int*s,const U*g,const int*tags,const U*l){
    group=g;
    memcpy(left,l,12);
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    N3=C[125][3];
    for(int i=0;i<123;i++){
        mom[i]=s[i];tags3[i]=tags[i];
        for(int j=i;j<123;j++)for(int k=j;k<123;k++){
            U w[3]={i,j,k};
            int b=code(w,3),q=M+s[i]+s[j]+s[k];
            next3[b]=head3[q];head3[q]=b+1;
            pc3[b]=q;m3[b]=fact(w,3);
            par3[b]=tags[i]^tags[j]^tags[k];
            for(int t=0;t<48;t++){
                U y[3];transform(w,y,3,t);rots[b][t]=code(y,3);
            }
        }
    }
    int start=0;
    for(int p=0;p<=22000;p++){
        table3[p]=tab3+start;
        for(int i=head3[p];i;i=next3[i-1]){
            pos3[i-1]=dim[p]++;
            tab3[start++]=i-1;
            assert(dim[p]<1600);
        }
    }
    assert(start==N3);
}
static void clear3(int d){
    Dataset t=ds[d];
    free(t.off);free(t.head);free(t.next);free(t.mult);free(t.tags);free(t.rows);
    ds[d]=(Dataset){0};
}
void done3(void){for(int d=3;d<=6;d++)clear3(d);}
void make3(int d,int n,const U*h,const uint32_t*v){
    assert(n>0&&n<2700000&&d>=3&&d<=6);
    clear3(d);
    int k=d-3,N=C[122+k][k],masks[20],nm=0;
    for(int m=0;m<1<<d;m++)if(__builtin_popcount(m)==3)masks[nm++]=m;
    ALLOC(off,N+1,int);ALLOC(head,22001,int);ALLOC(next,N,int);
    ALLOC(tags,3*N,U);ALLOC(mult,N,U);
    uint32_t*rows=NULL;
    int partitions=(1<<21)-1;
    Q tr=0;
    for(int pass=0;pass<2;pass++){
        for(int i=0;i<n;i++){
            const U*w=h+d*i;
            assert(v[i]<(1<<24));
            if(!pass){
                X z=(X)v[i]*v[i]*fact(w,d)*nm;
                assert(z<((Q)1<<57)-tr);tr+=z;
            }
            for(int l=0;l<nm;l++){
                U a[3],b[3];int x=0,y=0;
                for(int j=0;j<d;j++)if((masks[l]>>j)&1)b[x++]=w[j];else a[y++]=w[j];
                int t=code(a,k),u=code(b,3);
                if(!pass){
                    if(!mult[t]){
                        int p=pc3[u];
                        next[t]=head[p];head[p]=t+1;
                        mult[t]=fact(a,k);
                        for(int j=0;j<k;j++)tags[3*t+j]=tags3[a[j]];
                    }
                    off[t]+=(v[i]+partitions-1)/partitions;
                }else{
                    int z=v[i];
                    while(z>0){
                        unsigned part=z>partitions?partitions:z;
                        rows[--off[t]]=(part<<11)|pos3[u];
                        z-=part;
                    }
                }
            }
        }
        if(!pass){
            for(int k=1;k<=N;k++)off[k]+=off[k-1];
            assert(off[N]>0&&off[N]<54000000);
            rows=calloc(off[N],sizeof(uint32_t));assert(rows);
        }
    }
    ds[d]=(Dataset){off,head,next,mult,tags,rows};
}
static inline int tp(int i,int j){
    int mx=i>j?i:j,mn=i+j-mx;
    return mx*(mx+1)/2+mn;
}
static void fill3(int p,Q*local){
    for(int d=3;d<=6;d++){
        Dataset a=ds[d];
        int st=d==3?0:d==4?1:d==5?2:10;
        for(int l=a.head[p];l;l=a.next[l-1]){
            int t=l-1,start=a.off[t],end=a.off[t+1];
            int u=st,v=st,w=st;
            if(d>=5){u+=a.tags[3*t];v+=a.tags[3*t+1];w+=a.tags[3*t+2];}
            for(int i=start;i<end;i++){
                int z=a.rows[i]&2047;
                Q x=(Q)(a.rows[i]>>11)*a.mult[t];
                for(int j=start;j<=i;j++){
                    int r=a.rows[j]&2047;
                    Q m=x*(a.rows[j]>>11);if(j<i&&z==r)m*=2;
                    Q*dst=local+18*tp(z,r);
                    dst[u]+=m;
                    if(d>=5)dst[v]+=m;
                    if(d==6)dst[w]+=m;
                }
            }
        }
    }
}
static int select3(int p,int nf,const U*fix,Rep*r){
    int cnt=0,n=dim[p];
    for(int x=0;x<n;x++)for(int y=x;y<n;y++){
        int a=table3[p][x],b=table3[p][y],s=0;
        for(int i=0;i<nf;i++){
            int A=pos3[rots[a][fix[i]]],B=pos3[rots[b][fix[i]]];
            if(A>B){int z=A;A=B;B=z;}
            if(A<x||(A==x&&B<y)){s=0;break;}
            if(A==x&&B==y)s+=1+(A==B);
        }
        if(!s)continue;
        assert(96%s==0);
        r[cnt++]=(Rep){a,b,192/s*m3[a]*m3[b]};
    }
    return cnt;
}
static void dot3(int n,const Rep*r,const Q*grid,X*dst){
    for(int t=0;t<n;t++){
        const Q *row=grid+t*WIDTH;
        int count=0,ix[WIDTH]; Q value[WIDTH];
        for(int j=0;j<WIDTH;j++)if(row[j]){ix[count]=j;value[count++]=row[j];}
        for(int i=0;i<count;i++){
            X v=(X)r[t].w*value[i];
            X *a=dst+ix[i]*WIDTH;
            for(int j=i;j<count;j++)a[ix[j]]+=v*value[j];
        }
    }
}
void table3out(const U*comp,X*dst){
    long long total=0,used=0;
    for(int p=0;p<=22000;p++)if(head3[p]){
        int first=head3[p]-1,n=dim[p],best=p,nf=0;
        U fix[48];
        for(int g=0;g<48;g++){
            int q=pc3[rots[first][g]];
            if(q==p)fix[nf++]=g;
            if(q<best)best=q;
        }
        if(best<p)continue;
        int len=n*(n+1)/2;
        ALLOC(r,len,Rep);
        int rows=select3(p,nf,fix,r);
        assert(rows<=210000);
        for(int t=0;t<rows;t++)total+=r[t].w/(2*m3[r[t].i]*m3[r[t].j]);
        ALLOC(grid,rows*WIDTH,Q);ALLOC(local,len*18,Q);
        int taken[12]={0};
        for(int q=0;q<12;q++)if(!taken[q]){
            int p2=pc3[rots[first][left[q]]];
            assert(dim[p2]==n);
            memset(local,0,sizeof(Q)*len*18);
            fill3(p2,local);
            for(int h=q;h<12;h++)if(!taken[h]){
                int g=-1;
                for(int j=0;j<4;j++){
                    int k=comp[48*j+left[h]];
                    if(pc3[rots[first][k]]==p2){g=k;break;}
                }
                if(g<0)continue;
                taken[h]=1;
                for(int t=0;t<rows;t++){
                    int x=pos3[rots[r[t].i][g]],y=pos3[rots[r[t].j][g]];
                    memcpy(grid+t*WIDTH+18*h,local+tp(x,y)*18,18*sizeof(Q));
                }
            }
        }
        free(local);
        int z=par3[first];
        dot3(rows,r,grid,dst+z*WIDTH*WIDTH);
        used+=rows;
        if(rows>100000){fprintf(stderr,"p %d n %d rows %d sum %lld\n",p,n,rows,used);fflush(stderr);}
        free(grid);free(r);
    }
    assert(total==146865824);
    for(int z=0;z<8;z++)for(int a=0;a<WIDTH;a++)for(int b=a+1;b<WIDTH;b++)
        dst[(z*WIDTH+b)*WIDTH+a]=dst[(z*WIDTH+a)*WIDTH+b];
}
