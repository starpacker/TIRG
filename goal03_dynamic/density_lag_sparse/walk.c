#include "forms.c"
/* Count stabilizers by checking multiset equality. Sum in long double. */
API int walk(int n,Row*t,int rows,byte*bits,double*out){
    int count[123]={0};
    long double value[4]={0},err=0,mass=0;
    for(int l=0;l<rows;l++){
        Row a=t[l];
        byte h[10];
        U k=a.k;
        int p=0;
        for(int j=n-2;j>=0;j--){
            h[j]=k%128;k/=128;
            REQUIRE(h[j]<123);
            p-=w[h[j]];
        }
        REQUIRE(abs(p)<OFFSET&&look[p+OFFSET]>=0);
        h[n-1]=look[p+OFFSET];
        int r=0,code=0;
        long double weight=1;
        U rots=0;
        for(int j=0;j<n;j++){
            int i=h[j];
            REQUIRE((!j||i>=h[j-1])&&first[i]>=h[0]);
            r+=s[i];code^=bits[i];
            weight*=s[i]/(500.L*++count[i]);
            if(first[i]==h[0])rots|=move[i];
        }
        REQUIRE(r==a.freq);
        int fixed=0;
        for(;rots;rots&=rots-1){
            int u=__builtin_ctzll(rots),j=0;
            while(j<n&&count[action[u][h[j]]]>0){
                count[action[u][h[j]]]--;j++;
            }
            fixed+=j==n;
            while(j){j--;count[action[u][h[j]]]++;}
        }
        for(int j=0;j<n;j++)count[h[j]]--;
        REQUIRE(fixed>0&&48%fixed==0);
        long double y=sqrtl(weight*(48/fixed)*r/500.L)/(1LL<<46);
        err+=y*a.eps;
        mass+=y*llabs(a.norm);
        for(int j=0;j<3;j++)value[j]+=y*((code>>j)&1?-a.norm:a.norm);
    }
    for(int j=0;j<3;j++)out[j]=value[j];
    out[3]=err;out[4]=mass;
    return 0;
}
