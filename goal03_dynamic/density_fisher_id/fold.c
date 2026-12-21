// No product contraction here. Fold the signed coefficients of |A|^2 directly.
#include "../density_hist_six/rank.c"
int rank6(void){return 0;}
void fold6(int m,const U *h, const int *v0,const int *e0,I*t){
    for(int i=0;i<m;i++,h+=6){
        int p=0;
        for(int j=0;j<6;j++){assert(h[j]<123 && (!j||h[j-1]<=h[j]));p+=mom[h[j]];}
        assert(!p&&lookup(h)>=0&&lookup(h)<nwords);
        int r=assign[lookup(h)];assert(r>=0&&r<norb);
        t[2*r]+=v0[i];t[2*r+1]+=e0[i];
    }
}
void fold0(int d,int m,const U*h,U*out,U*cnt){
    assert(d>0&&d<6);
    for(int i=0;i<m;i++,h+=d,out+=d){
        memcpy(out,h,d);
        int stabilizer=0;
        for(int j=0;j<48;j++){
            U u[6];transform(h,u,d,j);
            if(!memcmp(h,u,d))stabilizer++;
            if(memcmp(out,u,d)>0)memcpy(out,u,d);
        }
        assert(stabilizer&&48%stabilizer==0);
        cnt[i]=48/stabilizer;
    }
}
