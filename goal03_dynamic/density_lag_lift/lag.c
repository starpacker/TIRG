/* C,P only. Unused K entries never populated or read. */
#include "../density_static_lift/directed.c"
API int initialize(int count,Entry*src){
    REQUIRE(sizeof(Entry)==424);
    for(int j=0;j<5;j++){
        off[j]=j?off[j-1]+choose(121+j,j-1):0;
        for(int i=0;i<123;i++)code[j][i]=choose(i+j,j+1);
    }
    REQUIRE(off[4]==B3&&B3+choose(126,4)==B4);
    C0=calloc(B3,sizeof(L));
    K0=calloc(B3*123,sizeof(L));
    P0=calloc(B4,sizeof(L));
    REQUIRE(C0&&K0&&P0);
    for(int u=0;u<count;u++){
        Entry*e=src+u;int n=e->n;
        REQUIRE(n>=1&&n<=5);
        for(int r=0;r<48;r++){
            byte h[5];
            for(int i=0;i<n;i++)h[i]=action[r][e->H[i]];
            for(int i=0;i<n;i++){
                byte t[4];int l=0;
                for(int a=0;a<n;a++)if(i!=a)t[l++]=h[a];
                int z=rank4(t,l);
                REQUIRE(z<B4&&(!P0[z]||P0[z]==e->p));
                P0[z]=e->p;
                if(l<=3){
                    REQUIRE(z<B3&&(!C0[z]||C0[z]==e->c));
                    C0[z]=e->c;
                }
            }
        }
    }
    return 0;
}
