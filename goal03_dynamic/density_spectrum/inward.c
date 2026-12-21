/* Incoming edges of selected terms on support of the full low-frequency constraints. */
#include "../density_oct/basis.c"
enum{M=1<<22};
static U labels[M];
static I amp[M];
static int addr(U key){
    U k=(key*11400714819323198485ULL)>>42;
    while(labels[k] && labels[k]!=key)k=(k+1)&(M-1);
    return k;
}
API int ingest(const char*file,int h,int cut){
    REQUIRE(h==7 || h==8);
    byte slab[4096][32];
    FILE*f=fopen(file,"rb");REQUIRE(f);
    size_t n;
    int t=0;
    while((n=fread(slab,32,4096,f))){
        for(size_t i=0;i<n;i++){
            byte *a=slab[i];
            if(a[15]>cut)continue;
            int st;
            U key=minimum(a,h,&st);
            REQUIRE(key==pack(a,h) && a[14]*st==48);
            key|=(U)h<<56;
            int j=addr(key);
            REQUIRE(!labels[j]);
            labels[j]=key;
            I z;memcpy(&z,a+16,16);
            REQUIRE(z<((I)1<<95) && z>-((I)1<<95));
            amp[j]=z*st;t++;
            REQUIRE(t<2400000);
        }
    }
    REQUIRE(feof(f)&&!fclose(f));
    return t;
}
static I incoming(const byte*H,int n,int a,int b,int c){
    int x=H[a],y=H[b],v=w[x]+w[y];
    if(c>=0)v+=w[H[c]];
    int p=look[OFFSET+v];
    if(p<0)return 0;
    byte u[8];int h=0,m=0;
    for(int i=0;i<n;i++)if(i!=a && i!=b && i!=c){
        u[h++]=H[i];m+=H[i]==p;
    }
    u[h++]=p;
    int st;
    U key=minimum(u,h,&st)|((U)h<<56);
    I z=amp[addr(key)];
    if(!z)return 0;
    int val;
    if(c>=0){
        int l=H[c];
        val=-250*(x==l?1:x==y || y==l?3:6);
    }else{
        int delta=(s[x]+s[y]-s[p]-1487)/4500;
        val=(x==y?1:2)*(135*delta-618);
    }
    return z*val*(m+1);
}
API int evaluate(const byte*keys,int n,byte*out){
    for(int j=0;j<n;j++){
        const byte*a=keys+16*j;
        int i=1,m=0;
        byte H[10];
        while(i<16 && a[i] && a[i]<62){REQUIRE(m<10);H[m++]=a[i++]-1;}
        for(int l=0;l<a[0];l++){REQUIRE(m<10);H[m++]=61;}
        while(i<16 && a[i]){REQUIRE(m<10 && a[i]>62 && a[i]<=123);H[m++]=a[i++]-1;}
        REQUIRE(m==9 || m==10);
        int ord=0,mul=1,total=0,rate=0;
        for(int l=0,t=1;l<m;l++){
            total+=w[H[l]];rate+=s[H[l]];
            REQUIRE(!l || H[l]>=H[l-1]);
            t=l && H[l]==H[l-1]?t+1:1;mul*=t;
        }
        REQUIRE(!total);
        for(int r=0;r<48;r++){
            byte u[10];
            for(int l=0;l<m;l++){
                byte x=action[r][H[l]];
                int k=l;
                while(k && u[k-1]>x){u[k]=u[k-1];k--;}
                u[k]=x;
            }
            int d=memcmp(u,H,m);
            REQUIRE(d>=0);
            ord+=!d;
        }
        REQUIRE(ord && 48%ord==0);
        int orbit=48/ord;
        I z=0;
        for(int l=0;l<m;l++){
            if(l && H[l]==H[l-1])continue;
            for(int b=l+1;b<m;b++){
                if(b>l+1 && H[b]==H[b-1])continue;
                if(m==9)z+=incoming(H,m,l,b,-1);
                for(int c=b+1;c<m;c++){
                    if(c>b+1 && H[c]==H[c-1])continue;
                    z+=incoming(H,m,l,b,c);
                }
            }
        }
        byte*rec=out+32*j;
        memcpy(rec,&z,16);memcpy(rec+16,&rate,4);memcpy(rec+20,&mul,4);
        memcpy(rec+24,&orbit,4);memcpy(rec+28,&m,4);
    }
    return 0;
}
