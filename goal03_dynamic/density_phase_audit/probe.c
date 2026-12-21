/* Only inspect the requested rows, using the upstream callback and Gram. */
#define EXTRA
#include "../density_phase_current/trace.c"
API int witness(int m,int n,byte*H,double*sol,double*block){
    REQUIRE(m==7||m==8);
    rankO=m;rhs=sol;
    nseen=0;nimg=0;
    for(int i=0;i<n;i++){
        cov=block+(size_t)i*(m*9+1)*36;
        int u=term7(H+i*m);
        if(u)return u;
    }
    REQUIRE(nseen==n);
    return 0;
}
