/* Added weighted Z polarization kernel. All coefficients in 1e-15 grid. */
#define Z0 1000000000000000LL
static L Z2[M],Z3[M*M],Z4[M*M*M];
API int polar(const u8 *h,const L *val,int n){
    for(int i=0;i<n;i++){
        const u8 *H=h+5*i;
        L z=val[i];CHECK(norm64(z)<=100*Z0);
        int d=H[4];CHECK(d>=2&&d<=4);
        for(int j=0;j<d;j++)CHECK(H[j]<M);
        if(d==2)Z2[H[0]]=Z2[H[1]]=z;
        if(d==3)for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(a!=b)
            Z3[POS(H[a],H[b])]=z;
        if(d==4)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)
            for(int c=0;c<4;c++)if(c!=a&&c!=b)Z4[POS3(H[a],H[b],H[c])]=z;
    }
    return 0;
}
static inline L extra(const u8 *H,int d){
    L y=0;int (*s)[8]=subm[d-6];int count=subs[d-6];
    if(d==6){
        for(int i=1;i<6;i++)for(int j=0;j<i;j++)if(H[i]+H[j]==122){
            u8 w[4];
            for(int a=0,k=0;a<6;a++)if(a!=i&&a!=j)w[k++]=H[a];
            int p=POS3(w[0],w[1],w[2]);
            y+=(L)(((I)Z2[H[i]]*F4[p]+(I)Z4[p]*F2[H[i]])/Z0);
        }
    }
    for(int l=0;l<count;l++){
        int *v=s[l];
        int i=H[v[0]],j=H[v[1]],k=H[v[2]],p=K[i]+K[j]+K[k];
        if(d==8)p+=K[H[v[3]]];
        if((d>=7&&p)||(d==6&&idx[p+O]<0))continue;
        int left=d==8?4:3;
        int a=H[v[left]],b=H[v[left+1]],c=H[v[left+2]];
        int I3=POS3(i,j,k),J3=POS3(a,b,c),I2=POS(i,j),J2=POS(a,b);
        if(d==6){
            y+=(L)((((I)Z4[I3]*F4[J3]+(I)Z4[J3]*F4[I3])*500)/((I)Z0*Q[idx[p+O]]));
            if(!p)y+=(L)(((I)Z3[I2]*F3[J2]+(I)Z3[J2]*F3[I2])/Z0);
        }else if(d==7){
            y+=(L)(((I)Z3[I2]*F4[J3]+(I)Z4[J3]*F3[I2])/Z0);
        }else{
            y+=(L)(((I)Z4[I3]*F4[J3]+(I)Z4[J3]*F4[I3])/Z0);
        }
    }
    return y;
}
API L polar_probe(const u8 *H,int d){return extra(H,d);}
