#include "../density_replica/field.c"
#include "low_guard.h"
PUB void guard_batch(const Table *p,int size,const double *z,int nr,const double *r,
                     double tau,double *out){
    REP(i,size){
        LowMode a;
        double *d=out+(2+22*nr)*i;
        d[0]=low_fast(p,z+i*n,tau,d+1);
        low_mode(p,z+i*n,&a);
        REP(j,nr){
            double *o=d+2+22*j;
            low_checked(&a,r[j],tau,o,o+11);
        }
    }
}
