/* Insert the early readouts into a marked derivative before D_3. */
#include "../density_full_mark/gradient.c"
static int root;
API int newroot(int x,const byte*g,int order){
    REQUIRE(x>=0 && x<123 && order>0 && 48%order==0);
    root=x;
    for(int r=0;r<48;r++)memcpy(action[r],g+(r%order)*123,123);
    for(int i=0;i<123;i++){
        first[i]=123;move[i]=0;
        for(int t=0;t<48;t++){
            int a=action[t][i];
            if(first[i]>a){first[i]=a;move[i]=0;}
            if(first[i]==a)move[i]|=(U)1<<t;
        }
    }
    len=0;
    return begin();
}
static int insertmask(byte*h,int n,const byte*E,int m,int nb,const double*amp,int mask,double scale){
    if(!m){
        if(n==nb)return 0;
        return accumulate(h,n,nb,amp[mask]*scale);
    }
    REQUIRE(n<7);
    int x=E[m-1];
    h[n]=x;
    REQUIRE(!insertmask(h,n+1,E,m-1,nb+1,amp,mask|(1<<(m-1)),scale));
    int cnt=0,pos=-1;
    for(int i=0;i<n-nb;i++)if(h[i]+x==122){cnt++;pos=i;}
    if(cnt){
        byte z[8];memcpy(z,h,pos);memcpy(z+pos,h+pos+1,n-pos-1);
        REQUIRE(!insertmask(z,n-1,E,m-1,nb,amp,mask,scale*cnt*500./s[x]));
    }
    return 0;
}
API int insert(const Term*t,int n,const byte*E,int m,const double*amp){
    for(int i=0;i<n;i++){
        int b=t[i].n;
        byte h[8];REQUIRE(b+m<=7 && b);
        memcpy(h,t[i].h,b);
        int rc=insertmask(h,b,E,m,0,amp+i*(1<<m),0,1.);
        if(rc)return rc;
    }
    return len;
}
API int display(double*out,U*counts,const char*dest){
    FILE*f=dest?fopen(dest,"wbx"):NULL;REQUIRE(!dest||f);
    for(int i=1;i<=len;i++){
        Cell*c=items+i;
        U tag=c->tag;int n=tag>>56,st=0;
        byte h[8]={0};
        for(int j=n-1;j>=0;j--){h[j]=tag&127;tag>>=7;}
        REQUIRE(minimum(h,n,&st)==pack(h,n));
        double var=st/48.,lambda=0;
        int sum=w[root];
        for(int j=0,t=1;j<n;j++){
            t=j && h[j]==h[j-1]?t+1:1;
            lambda+=s[h[j]]/500.;var*=t*500./s[h[j]];sum+=w[h[j]];
        }
        REQUIRE(!sum);
        double *p=out+4*n;
        double mu=0;
        for(int j=0;j<n;j++){
            double q=s[h[j]]/500.,a=c->all-c->early[j];
            mu+=q*a;
            p[0]+=var*q*a*a;
            p[1]+=var*q*a*a/(lambda-q+2.974);
            p[2]+=var*q*a*a*(lambda-q);
        }
        p[3]+=var*mu*mu/lambda;
        counts[n]++;
        if(f)REQUIRE(fwrite(c,sizeof(Cell),1,f)==1);
    }
    free(heads);free(items);
    if(f)REQUIRE(!fclose(f));
    return len;
}
