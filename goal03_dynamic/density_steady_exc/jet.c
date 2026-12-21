#include "jet.h"
PUB int jetsize(void){return sizeof(Jet);}
PUB void jetblock(const Jet*A,int l,const double*z,double*out){REP(j,l)jetrow(A,z+123*j,out+4*j);}
