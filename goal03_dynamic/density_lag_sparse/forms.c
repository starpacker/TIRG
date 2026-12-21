#include "apply.c"
#define PLUS(t,x) REQUIRE(!__builtin_add_overflow((t),(x),&(t)))
typedef struct {byte k[16]; L id,val;} Band;
static int findrow(Row *t,int rows,U k){
    int a=0,b=rows;
    while(b>a){
        int c=a+((b-a)>>1);
        if(t[c].k<k)a=c+1;
        else b=c;
    }
    return a==rows||t[a].k!=k?-1:a;
}
API int gridrow(int n,Row*t,int rows,I *hist){
    for(int i=0;i<rows;i++){
        int j=t[i].freq-n*1487;
        REQUIRE(j>=0&&j%4500==0&&j<=4500*9*n);
        REQUIRE(t[i].eps>=0&&(!i||t[i-1].k<t[i].k));
        I *p=hist+5*(j/4500);
        PLUS(p[0],(I)t[i].norm*t[i].norm);
        PLUS(p[1],(I)t[i].eps*t[i].eps);
        p[2]++;
    }
    return 0;
}
typedef struct {byte h[8]; int rate,orb;double v[7];} Old;
API int fold(int n,Row*t,int rows,I*hist,Old*u,int count,int *cursor){
    REQUIRE(sizeof(Old)==72);
    int j=*cursor;
    for(int i=0;i<count&&j<rows;i++){
        U k=pack(u[i].h,n-1);
        REQUIRE(k<=t[j].k);
        if(k!=t[j].k)continue;
        REQUIRE(t[j].freq==u[i].rate);
        I *p=hist+5*((u[i].rate-1487*n)/4500);
        for(int v=0;v<2;v++){
            double x=u[i].v[2*v];
            REQUIRE(fabs(x)<8);
            PLUS(p[3+v],(I)(L)(x*(1LL<<46))*t[j].norm);
        }
        j++;
    }
    *cursor=j;
    return 0;
}
API int project(int count,Band*b,Row**t,int*length,L*factor,I*out,I*check){
    REQUIRE(sizeof(Band)==32);
    for(int i=0;i<count;i++){
        L id=b[i].id,x=b[i].val;
        REQUIRE(id&&id>=-7959&&id<=7959);
        PLUS(check[0],(I)x*x);
        int zeros=b[i].k[0],n=zeros;
        if(n>10)continue;
        byte h[10];
        for(int k=1;k<16&&b[i].k[k];k++){
            if(n++==10)break;
            h[n-1]=b[i].k[k]-1;
        }
        if(n>10||n<3)continue;
        for(int k=0;k<zeros;k++)h[k]=61;
        for(int k=1;k<n;k++){
            int j=k,r=h[k];
            while(j&&h[j-1]>r){h[j]=h[j-1];j--;}
            h[j]=r;
        }
        int j=findrow(t[n],length[n],pack(h,n-1));
        if(j<0)continue;
        Row a=t[n][j];
        REQUIRE((id>0)==(a.freq<72000));
        L f=factor[100*n+(a.freq-n*1487)/4500];
        I z=((I)f*a.norm)/((I)1<<48);
        REQUIRE(z>-(1LL<<60)&&z<(1LL<<60));
        PLUS(out[(id>0?id:-id)-1],z*x);
        check[n]++;
    }
    return 0;
}
