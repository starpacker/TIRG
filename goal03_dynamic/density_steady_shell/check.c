#include "../density_replica/field.c"
#include "shell.h"
PUB void batch(const Table *p,int size,const double *z,int nr,const double *r,
               int m,int k,double tau,double *out){
    REP(i,size){
        LowMode a;
        double *d=out+(2+22*nr)*i;
        d[0]=shell_fast(p,z+i*n,m,k,tau,d+1);
        shell_mode(p,z+i*n,&a);
        REP(j,nr){
            double *o=d+2+22*j;
            shell_checked(&a,r[j],m,k,tau,o,o+11);
        }
    }
}
PUB void static_controls(const Table*p,int size,const double*z,double*out){
    REP(i,size){
        const double*x=z+i*n;
        double *d=out+10*i,g;
        d[0]=low_fast(p,x,1.,&g);
        LowMode v;
        shell_mode(p,x,&v);
        int q=1;
        double t=x[0]+.824;
        for(int m=4;m<=8;m+=2)for(int k=2;k<=4;k++){
            double val=v.p*(m*(m-1)+m*t*v.u)+sq(t)*(4*k*k+2*k*v.e
                 -(20*k+m*(1.+.5*v.s))*v.p-k*t*v.d-(m/6.+k)*sq(t)*v.p);
            d[q++]=shell_power(sq(t),m/2-1)*shell_power(v.p,k-1)*val/16.;
        }
    }
}
PUB void fees(const Table *p,int size,const double *z,int nr,const double *r,
               int m,int k,double *out){
    REP(i,size){
        LowMode a;
        shell_mode(p,z+i*n,&a);
        REP(j,nr)REP(w,2){
            ShellJoint b;
            shell_prepare(&a,r[j],w?-1:1,m,k,&b);
            double *o=out+129*((i*nr+j)*2+w);
            REP(l,128)o[l]=shell_fee(&b,l*.0625,(l+1)*.0625);
            o[128]=shell_tail(&b);
        }
    }
}
