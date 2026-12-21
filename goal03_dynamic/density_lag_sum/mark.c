/* Retain creation labels on the surviving early legs of the OU proxy. */
#include <stdint.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint8_t B;
typedef struct {B n,h[7];double c;} Word;
typedef struct {uint32_t id,row;double w;} Item;
typedef struct {uint64_t key;double w;} Big;
static const B *E,*birth,*sym;
static const int *starts,*xyz;
static const double *cf,*iv;
static int ne,top,ns,size,cap,current;
static Item*target;
static int emit(B *H,int n,int r,int mask,double x){
    if(n-r>top)return 1;
    if(!r){
        if((!n&&top<=4)||n>6||size>=cap)return 0;
        uint64_t best=UINT64_MAX;
        for(int a=0;a<ns;a++){
            B V[6];
            for(int j=0;j<n;j++){
                int pos=j,v=sym[a*123+H[j]];
                while(pos&&v<V[pos-1]){V[pos]=V[pos-1];pos--;}
                V[pos]=v;
            }
            uint64_t k=0;
            for(int j=0;j<n;j++)k=128*k+V[j]+1;
            if(k<best)best=k;
        }
        if(top<=4)target[size++]=(Item){4*best+mask,current,x};
        else ((Big*)target)[size++]=(Big){4*best+mask+((uint64_t)current<<44),x};
        return 1;
    }
    int b=E[r-1];
    if(n+1<=top+r-1){
        H[n]=b;
        if(!emit(H,n+1,r-1,mask|(1<<(r-1)),x))return 0;
    }
    for(int k=0;k<n;k++)if(H[k]+b==122){
        B A[10];memcpy(A,H,k);memcpy(A+k,H+k+1,n-k-1);
        if(!emit(A,n-1,r-1,mask,x*iv[b]))return 0;
    }
    return 1;
}
static int add(const Word *w,int a,int b,int c,int d){
    int n=w->n;
    if(d>=0){
        int x=w->h[a],y=w->h[b],z=w->h[c],t=w->h[d];
        for(int l=0;l<3;l++)if(xyz[x*3+l]+xyz[y*3+l]+xyz[z*3+l]+xyz[t*3+l])return 1;
        B H[10];int p=0;
        for(int i=0;i<n;i++)if(i!=a&&i!=b&&i!=c&&i!=d)H[p++]=w->h[i];
        return emit(H,p,ne,0,-(1/iv[x]+1/iv[y]+1/iv[z]+1/iv[t])*iv[x]*iv[y]*iv[z]*iv[t]);
    }
    int key=(a<0?0:w->h[a]+1);
    if(b>=0)key=key*128+w->h[b]+1;
    if(c>=0)key=key*128+w->h[c]+1;
    int first=starts[key*2],last=starts[key*2+1];
    if(first==last)return 1;
    B H[10];int nr=0;
    for(int i=0;i<n;i++)if(i!=a&&i!=b&&i!=c)H[nr++]=w->h[i];
    int budget=top-nr-ne+3;
    int used=0;
    for(int i=0;i<ne;i++)for(int j=0;j<nr;j++)if(!(used&(1<<j))&&E[i]+H[j]==122){
        budget+=2;used|=1<<j;break;
    }
    for(int i=first;i<last&&birth[5*i+4]<=budget;i++){
        int m=birth[5*i];
        if(nr+m>top+ne)continue;
        memcpy(H+nr,birth+5*i+1,m);
        if(!emit(H,nr+m,ne,0,cf[i]))return 0;
    }
    return 1;
}
API int mark(int rows,int d,int count,int n,int limit,const B*e,const B*s,const int*vec,const double*iq,
    const int*t,const B*st,const double*coeff,const Word*data,Item*out){
    int fixed=d<0;
    if(fixed)d=-d;
    if(d<1||d>6||count>2||n>48||sizeof(Word)!=16||sizeof(Item)!=16||sizeof(Big)!=16||rows>=(1<<20))return -2;
    ne=count;top=d;ns=n;cap=limit;E=e;sym=s;xyz=vec;iv=iq;
    starts=t;birth=st;cf=coeff;target=out;size=0;
    for(current=0;current<rows;current++){
        const Word*w=data+current;
        int m=w->n;
        if(fixed&&!add(w,-1,-1,-1,-1))return -1;
        for(int a=0;a<m;a++){
            if(m<=top+ne+1&&!add(w,a,-1,-1,-1))return -1;
            for(int b=a+1;b<m;b++){
                if(m<=top+ne+2&&!add(w,a,b,-1,-1))return -1;
                for(int c=b+1;c<m;c++){
                    if(m<=top+ne+3&&!add(w,a,b,c,-1))return -1;
                    if(!fixed)for(int d=c+1;d<m;d++)if(!add(w,a,b,c,d))return -1;
                }
            }
        }
    }
    return size;
}
