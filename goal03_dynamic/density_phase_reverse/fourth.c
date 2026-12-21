#undef NDEBUG
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
typedef struct {uint64_t key;int64_t val;} term;
typedef unsigned __int128 big;
static uint64_t comb[135][11];
static int cmp(const void*p,const void*q){
    uint64_t a=((const term*)p)->key,b=((const term*)q)->key;
    return (a>b)-(a<b);
}
int fourth(int d,int n,const unsigned char*W,const int64_t*x,int groups,const int*G,int capacity,uint64_t*out){
    assert(0<=d&&d<=10&&0<n&&n<100000&&groups>0&&capacity>0&&capacity<14000000);
    for(int i=0;i<135;i++){
        comb[i][0]=1;
        if(i)for(int j=1;j<=10;j++)comb[i][j]=comb[i-1][j]+comb[i-1][j-1];
    }
    term *T=calloc(capacity,sizeof(term));assert(T);
    int z=0;uint64_t p=0;
    for(int g=0;g<groups;g++){
        int f=G[7*g],a=G[7*g+1],l=G[7*g+2],h=G[7*g+3],b=G[7*g+4],j=G[7*g+5],k=G[7*g+6];
        assert(1<=f&&f<=120&&a+b==d&&0<=a&&a<=5&&0<=b&&b<=5&&l>=0&&l<h&&h<=n&&j>=0&&j<k&&k<=n);
        for(int i=l;i<h;i++)for(int t=j;t<k;t++){
            int r=0,s=0,last=-1,v=1;uint64_t key=0;
            for(int u=0;u<d;u++){
                int A=r<a?W[i*5+r]:123;
                int B=s<b?122-W[t*5+b-1-s]:123;
                int w;
                if(A<B){w=A;r++;}else{w=B;s++;}
                assert(last<=w&&w<123&&w>=0);
                v=(last==w)?v+1:1;last=w;
                key+=comb[w+u][u+1];
            }
            assert(r==a&&s==b);
            __int128 y=(__int128)x[i]*x[t]*f;
            assert(y>=-INT64_MAX&&y<=INT64_MAX&&z<capacity);
            T[z++]=(term){key,(int64_t)y};
        }
    }
    assert(z==capacity);qsort(T,z,sizeof(term),cmp);
    big S=0;
    int count=0;
    for(int i=0;i<z;){
        int j=i;
        __int128 y=0;
        while(j<z&&T[j].key==T[i].key)y+=T[j++].val;
        if(y){
            uint64_t u=T[i].key;
            int last=-1,M=1,a=1,m=122+d-1;
            for(int b=d;b>0;b--){
                while(m>=0&&comb[m][b]>u)m--;
                assert(m>=b-1);
                int digit=m+1-b;
                a=(digit==last)?a+1:1;M*=a;last=digit;
                u-=comb[m--][b];
            }
            assert(!u&&M>0);
            big t=y<0?-y:y,c=(big)-1;
            assert(t<=c/t/M);
            big w=t*t*M;
            assert(S<=c-w);S+=w;count++;
        }
        i=j;
    }
    free(T);out[0]=S;out[1]=S>>64;return count;
}
