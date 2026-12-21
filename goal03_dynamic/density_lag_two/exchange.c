/* D4 on six incoming legs. Exact contraction on an unordered pair, merge all spectator orbits. */
#include <stdint.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef unsigned char B;
typedef uint64_t U;
typedef struct{int cap,used;U*key;int*head;double*value;} Tab;
static int dim,ns;
static B perm[48][123];
static int code[123],required;
static double var[123];
enum{O=30000,SPAN=60001};
static int size[SPAN];static B pair[SPAN][64][2];
API int start(int d,int g,int p,B*group,const int*w,const double*c){
    if(d<1||d>32||g<1||g>48)return -1;
    dim=d;ns=g;required=p;
    memcpy(code,w,sizeof(code));memcpy(perm,group,g*123);memcpy(var,c,sizeof(var));
    memset(size,0,sizeof(size));
    for(int i=0;i<123;i++)for(int j=i;j<123;j++){
        int v=O+w[i]+w[j];
        if(v<0||v>=SPAN||size[v]>=64)return -2;
        pair[v][size[v]][0]=i;pair[v][size[v]++][1]=j;
    }
    return 0;
}
static inline U canonical(const B*h,int n){
    U best=~0ULL;
    for(int g=0;g<ns;g++){
        B y[6];
        for(int j=0;j<n;j++){
            int x=perm[g][h[j]],k=j;
            while(k && y[k-1]>x){y[k]=y[k-1];k--;}
            y[k]=x;
        }
        U v=0;
        for(int j=0;j<n;j++)v=128*v+y[j]+1;
        if(v<best)best=v;
    }
    return best;
}
static inline void unpack(U k,B*h,int n){
    for(int i=n-1;i>=0;i--){h[i]=(k&127)-1;k>>=7;}
}
static inline int emit(Tab*t,U word,double c,const double*y){
    U j=((word*11400714819323198485ULL)>>32)*(2*t->cap)>>32;
    while(t->head[j]&&t->key[t->head[j]-1]!=word)if(++j==2*t->cap)j=0;
    if(!t->head[j]){
        if(t->used>=t->cap)return -1;
        t->key[t->used]=word;
        t->head[j]=++t->used;
    }
    double*z=t->value+((U)t->head[j]-1)*dim;
    for(int k=0;k<dim;k++)z[k]+=c*y[k];
    return 0;
}
API int erase(Tab*t,int n,const U*ids,const double*X){
    for(int i=0;i<n;i++){
        B h[6];unpack(ids[i],h,6);
        for(int j=0;j<6;j++)for(int k=0;k<j;k++){
            B r[4];int c=0;
            for(int l=0;l<6;l++)if(l!=j&&l!=k)r[c++]=h[l];
            if(emit(t,canonical(r,4),-var[h[j]]-var[h[k]],X+i*dim))return -1;
        }
    }
    return 0;
}
API int restore(Tab*t,Tab*out,U*hits){
    for(int i=0;i<t->used;i++){
        B h[6];unpack(t->key[i],h,4);
        int p=O+required;
        for(int j=0;j<4;j++)p-=code[h[j]];
        if(p<0||p>=SPAN||!size[p])return -2;
        *hits+=size[p];
        for(int l=0;l<size[p];l++){
            h[4]=pair[p][l][0];h[5]=pair[p][l][1];
            if(emit(out,canonical(h,6),h[4]==h[5]?.5:1.,t->value+i*dim))return -3;
        }
    }
    return 0;
}
API int norm(Tab*out,double*gram){
    for(int i=0;i<out->used;i++){
        B h[6];unpack(out->key[i],h,6);
        double f=1;
        int st=0,p=required;
        for(int j=0,r=0;j<6;j++){
            if(h[j]>=123 || (j>0 && h[j]<h[j-1]))return -1;
            r=j&&h[j]==h[j-1]?r+1:1;
            p-=code[h[j]];f*=var[h[j]]*r;
        }
        for(int g=0;g<ns;g++){
            int ok=1;
            for(int j=0;j<6;){
                int k=j+1,t=0;
                while(k<6&&h[k]==h[j])k++;
                for(int l=0;l<6;l++)t+=h[l]==perm[g][h[j]];
                if(t!=k-j){ok=0;break;}
                j=k;
            }
            st+=ok;
        }
        if(!st||ns%st||p)return -2;
        f*=st/(double)ns;
        const double*x=out->value+i*dim;
        for(int j=0;j<dim;j++)for(int k=0;k<=j;k++)gram[j*dim+k]+=x[j]*x[k]*f;
    }
    return 0;
}
