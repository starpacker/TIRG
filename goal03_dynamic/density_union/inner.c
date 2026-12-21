#include "../density_adjoint4/integer.c"
/* Integer residual y before multiplication by sqrt(orbit*cov/mult). */
API int batch_inner(const u8*src,int size,u8*out){
    for(int j=0;j<size;j++){
        const u8*key=src+34*j;
        uint16_t d;
        memcpy(&d,key+32,2);
        if(d<6 || d>8)continue;
        u8 h[8];int n=0;
        for(int i=0;i<key[0];i++){CHECK(n<d);h[n++]=61;}
        for(int i=1;i<16&&key[i];i++){
            u8 x=key[i]-1;
            CHECK(x<M && n<d);
            int k=n++;
            while(k && h[k-1]>x){h[k]=h[k-1];k--;}
            h[k]=x;
        }
        CHECK(n==d);
        int total=0;
        for(int i=0;i<n;i++)total+=Q[h[i]];
        int hits;
        L y=eval(h,n,total,&hits);
        if(!hits)continue;
        int ord=orbit(h,n),mul=mult(h,n);
        CHECK(ord>0 && 48%ord==0 && mul>0);
        memcpy(out+16*j,&y,8);
        memcpy(out+16*j+8,&ord,4);
        memcpy(out+16*j+12,&mul,4);
    }
    return 0;
}
