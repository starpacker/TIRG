#include "shift.h"
PUB int shiftsize(void){return sizeof(Shift);}
PUB void shiftblock(const Shift*A,int l,const double*z,double*out){REP(i,l)shiftrow(A,z+123*i,out+81*i);}
