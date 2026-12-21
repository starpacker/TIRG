#include "../density_mh_gate/price.c"
PUB void compare(const Plan *P, const double *x,double *y){
    Mode qx; Field xf,qf;
    scaleQ(P,x,qx);synth(P,x,xf);synth(P,qx,qf);
    double xx=0.,qq=0.;
    ALL(i){xx+=quad(xf[i]); qq+=quad(qf[i]);}
    xx/=N;qq/=N;
    y[0]=crude(fourth(xx),norm(x),norm(qx),fourth(qq));
    y[1]=narrow(P,x,xf,qx,xx,dot(x,x));
}
