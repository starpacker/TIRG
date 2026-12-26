#include "../density_replica/field.c"
#include "../density_steady_shift/shift.h"
#include "../density_steady_shell/shell.h"
static double corrected(const Shift*A,const double*z,double*b){
    /* Identical accumulation order as shiftrow for branch 2; skip derivatives. */
    ZJet y[123];
    const double rt=.7071067811865475244;
    y[0]=(ZJet){1.,0.};
    for(int i=1;i<62;i++){
        y[i]=(ZJet){rt*z[i],-rt*z[i+61]};
        y[i+61]=(ZJet){rt*z[i],rt*z[i+61]};
    }
    ZJet v[3][3]={0};
    REP(i,A->len[0]){
        const int*L=A->row[i];int t=L[0],h0=L[1],l=L[3],m=L[4],p=L[5];
        ZJet d=jpair(jpair(y[l],y[m]),y[p]);
        shiftadd(&v[h0][t],A->coeff[i][2],d);
    }
    double a=z[0];
    REP(i,3){
        b[i]=1.4142135623730950488*(v[0][i].r+a*(v[1][i].r+a*v[2][i].r));
        b[i+3]=-1.4142135623730950488*(v[0][i].i+a*(v[1][i].i+a*v[2][i].i));
    }
    return .0000031*(1.+fabs(a)+a*a);
}
static double length6(const double*x){
    double v=0.;REP(i,6)v+=sq(x[i]);return sqrt(v);
}
static double charge(double w,double h,double L,double C){
    /* truncated at -64 below and LC above, with w denoting the log weight */
    if(!(fabs(w)<100.&&h<100.*L))return L*C;
    double a=exp(w+(h>=0.?1.:-1.)*1.e-6)*L*expm1(h/L);
    return fmin(L*C,fmax(-64.,a+1.e-7+1.e-11*fabs(a)));
}
PUB void bounded(const Table*p,const Shift*A,int count,const double*x,int cases,const double*f,double*result){
    REP(i,count){
        const double*z=x+123*i;
        double *out=result+3*i*cases;
        double a=z[0]+.824;
        if(!(fabs(a)<6.99&&norm(z)<9.99)){
            REP(j,cases)REP(h,3)out[3*j+h]=f[4*j]*f[4*j+1];
            continue;
        }
        double d[13],b[6],er,es;
        row(p,z,d);
        double eps=corrected(A,z,b);
        double m[3]={length6(d+1)+1e-7,length6(d+7)+1e-7,length6(b)+eps};
        const double g=low_fast(p,z,.0625,&er),s=shell_fast(p,z,8,4,.0625,&es);
        REP(j,cases){
            const double*P=f+4*j;
            double v=P[2]*16.*(g+er),w=P[3]*16.*(s+es);
            REP(k,3){
                double h=quad(m[k]);
                out[3*j+k]=charge(d[0],h+v+w+1.e-10*(1.+h+fabs(v)+fabs(w)),P[0],P[1]);
            }
        }
    }
}
enum {CNT=64};
PUB void shifted(const Table*p,const Shift*A,int groups,const double*x,double*out) {
    REP(g,groups){
        double B0[CNT][6],e[CNT],w[CNT]={0};
        double t=0.,sum=0.;
        REP(i,CNT){
            const double*z=x+123*(CNT*g+i);
            if(!(norm(z)<9.99&&fabs(z[0])<6.99))continue;
            double u[13];
            row(p,z,u);
            e[i]=corrected(A,z,B0[i]);
            double a=length6(B0[i]);
            if(!(fabs(u[0])<100.&&a<20.))continue;
            e[i]=e[i]*(2*a+e[i])+1e-9;
            w[i]=fmax(0.,fmin(3.,exp(u[0]-.000001))-1.e-12);
            t+=w[i];sum+=sq(w[i]);
            REP(j,i)if(w[j]>0.){
                double a2=0.;
                REP(k,6)REP(l,6)a2+=sq(B0[i][k]*B0[i][l]-B0[j][k]*B0[j][l]);
                double r=fmax(0.,sqrt(a2)-e[i]-e[j]);
                sum+=2*w[i]*w[j]*exp(-r*r/14.);
            }
        }
        out[g]=fmax(0.,14.*(t-sqrt(sum))/CNT-1.e-8);
    }
}
