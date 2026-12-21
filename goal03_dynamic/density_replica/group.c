#include "field.c"
enum {R=64};
static double stat(const double*a,const double*b){
    double s=0.;
    REP(i,6)REP(j,6)s+=sq(a[i]*a[j]-b[i]*b[j]);
    /* each |a|<=20, displacement <=1e-7 for the whole vector */
    return sq(fmax(0.,sqrt(s)-.0000081));
}
PUB void group(const Table*p,int count,const double* x,double*out){
    REP(g,count){
        double u[R][13],v[R]={0},w=0.;
        REP(i,R){
            const double*z=x+123*(R*g+i);
            if(norm(z)>9.99)continue;
            row(p,z,u[i]);
            double m=0.;
            REP(j,12)m+=sq(u[i][j+1]);
            if(!(m<=399.&&fabs(u[i][0])<=100.))continue;
            v[i]=fmax(0.,fmin(3.,exp(u[i][0]-.000001))-1.e-12);
            w+=v[i];
        }
        REP(side,2){
            double s=0.,lambda=side?14.:7.;
            REP(i,R)if(v[i]>0.){
                s+=sq(v[i]);
                REP(j,i)if(v[j]>0.){
                    double a=stat(u[i]+1+6*side,u[j]+1+6*side);
                    s+=2*v[i]*v[j]*exp(-a/lambda);
                }
            }
            out[2*g+side]=fmax(0.,lambda*(w-sqrt(s))/R-.00000001);
        }
    }
}
