#include "../density_replica/field.c"
#include "low_mode.h"
/* out[batch, nr, 22], lo then hi, including the zero powers. */
PUB void low_batch(const Table *p,int size,const double *z,int nr,const double *r,
                   double tau,double *out){
    REP(i,size){
        LowMode a;
        low_mode(p,z+i*n,&a);
        REP(j,nr){
            double *o=out+22*(i*nr+j);
            low_coeff(&a,r[j],tau,o,o+11);
        }
    }
}
