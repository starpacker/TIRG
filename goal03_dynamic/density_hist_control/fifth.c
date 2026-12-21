/* Fifth chaos only. Reuse small helpers and exact input format. */
#include "low.c"
static int *target;
static V *sing[3];
static int *off;
static V *arr;
static inline Cell *fifth(U a,U b,U c,U d,U e) {
    // Merge sorted 3 and sorted 2.
    CMP(a,d); CMP(c,e); CMP(b,d); CMP(b,c); CMP(c,d);
    U f[4]={a,b,c,d};
    int r=target[code(f,4)];
    assert(a<=b&&b<=c&&c<=d&&d<=e&&r>=0&&r<20000);
    return dst+r;
}
static void newpairs(int r){
    int n=C[122+r][r],d=r+2;
    off=calloc(n+1,sizeof(int));assert(off);
    int num=(d*(d-1)/2)*counts[d];
    assert(num<=2200000);
    arr=calloc(num,sizeof(V));assert(arr);
    for(int pass=0;pass<=1;pass++){
        const U *h=word[d];
        for(int k=0;k<counts[d];k++,h+=d){
            assert(rad[d][k]>=0&&rad[d][k]<=65535);
            for(int a=0;a<d;a++)for(int b=a+1;b<d;b++){
                U t[3];int l=0;
                for(int i=0;i<d;i++)if(i!=a&&i!=b)t[l++]=h[i];
                int z=code(t,r);assert(z>=0&&z<n);
                if(!pass)off[z]++;
                else arr[--off[z]]=(V){val[d][k],rad[d][k],122-h[b],122-h[a]};
            }
        }
        if(!pass){
            for(int i=1;i<=n;i++)off[i]+=off[i-1];
            assert(off[n]==num);
        }
    }
    assert(off[0]==0);
}
static void emit(int d){
    newpairs(d-3);
    const U *h=word[d];
    for(int k=0;k<counts[d];k++,h+=d){
        I a=val[d][k],b=rad[d][k];
        if(d==5)add(fifth(h[0],h[1],h[2],h[3],h[4]),2,a,b,val[0][0],rad[0][0]);
        if(d==6)for(int z=0;z<d;z++)if(h[z]==61){
            U t[5];for(int i=0;i<5;i++)t[i]=h[i+(i>=z)];
            add(fifth(t[0],t[1],t[2],t[3],t[4]),2,a,b,val[1][0],rad[1][0]);
        }
        if(d>=4)for(int f=0;f<(1<<d);f++)if(__builtin_popcount(f)==4){
            U h0[4],t[2];int l=0,r=0;
            for(int i=0;i<d;i++){
                if((f>>i)&1)h0[l++]=h[i];
                else t[r++]=h[i];
            }
            V v=sing[r][code(t,r)];
            if(!v.j)continue;
            U w=122-v.i;
            CMP(h0[3],w);
            add(fifth(h0[0],h0[1],h0[2],h0[3],w),2*fact(t,r)*v.j,a,b,v.v,v.e);
        }
        for(int x=0;x<d;x++)for(int y=x+1;y<d;y++)for(int z=y+1;z<d;z++){
            U t[3];int j=0;
            for(int i=0;i<d;i++)if(i!=x&&i!=y&&i!=z)t[j++]=h[i];
            int ip=code(t,j);int m=2*fact(t,j);
            for(int w=off[ip];w<off[ip+1];w++){
                V v=arr[w];
                add(fifth(h[x],h[y],h[z],v.i,v.j),m,a,b,v.v,v.e);
            }
        }
    }
    free(off);free(arr);
}
int rank5(const int*map,const int*N,const U**Wrd,const int**Vls,const int**Ers,Cell*result){
    for(int i=0;i<130;i++){
        C[i][0]=1;
        if(i)for(int j=1;j<=4;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    dst=result;target=(int*)map;
    assert(N[0]==1&&N[1]==1&&Wrd[1][0]==61);
    for(int i=0;i<=6;i++){
        counts[i]=N[i];assert(N[i]>0&&N[i]<2700000);
        word[i]=Wrd[i];val[i]=Vls[i];rad[i]=Ers[i];
        for(int j=0;j<N[i];j++){
            assert(abs(val[i][j])<500000000&&rad[i][j]>=0&&rad[i][j]<1000000);
        }
        if(i>0&&i<=3){
            V *map1=sing[i-1]=calloc(C[121+i][i-1],sizeof(V));assert(map1);
            const U*h=word[i];
            for(int j=0;j<N[i];j++,h+=i){
                assert(rad[i][j]<=65535);
                for(int p=0;p<i;p++){
                    U t[2];int l=0;
                    for(int x=0;x<i;x++)if(x!=p)t[l++]=h[x];
                    V*v=map1+code(t,l);
                    if(!v->j)*v=(V){val[i][j],rad[i][j],h[p],1};
                    else {assert(v->i==h[p]);v->j++;}
                }
            }
        }
        if(i>=3)emit(i);
    }
    for(int i=0;i<3;i++)free(sing[i]);
    return 0;
}
