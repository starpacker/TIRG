#include "../density_replica/field.c"
#include "logpoly.h"
PUB void test_log(const Table*p,const double*z,double r,int sign,double*o){
    LogPoly a;
    logpoly(p,z,&a);
    REP(j,5)o[j]=a.c[j];
    log_up(&a,r,sign,o+5);
    REP(j,6)o[10+j]=a.d[j];
    REP(j,2)REP(k,2)o[16+2*j+k]=a.g[j][k];
}
