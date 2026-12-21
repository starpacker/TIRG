#include "field.c"
#include "../density_steady_exc/jet.h"
/* Whitened gradient of log w for the cubic comparison. */
static void back(const Table *p,const double*z,double*gr){
    Field f;Mode x={0},y={0},rx={0},ry={0};
    x[0]=z[0];
    for(int i=1;i<62;i++){
        x[i]=x[i+61]=z[i]*.7071067811865475244;
        y[i+61]=-(y[i]=-z[i+61]*.7071067811865475244);
    }
    REP(a,p->len[0]){
        const double*t=p->tri[a];
        REP(c,3){
            int i=t[c],j=t[(c+1)%3],k=t[(c+2)%3];
            double re,im;
            rprod(x,y,i,j,&re,&im);
            rx[k]+=t[3]*re;ry[k]-=t[3]*im;
        }
    }
    double r2=0.;
    MODE(i)if(i)r2+=sq(z[i]);
    const double a0=z[0]+.824;
    const double e=10.25*fmax(0.,sqrt(r2+.025*sq(a0))-3.5);
    synth(&p->P,z,f);
    ALL(i)f[i]=-cub(f[i]+.824)/6;
    proj(&p->P,f,gr);
    MODE(i)gr[i]+=2*(.987+p->quad0[i])*z[i]-e*z[i];
    gr[0]+=p->term[1]+rx[0]+1.974*.824+p->aa-2.974*.824+e*(z[0]-.025*a0);
    for(int i=1;i<62;i++){
        gr[i]+=.7071067811865475244*(rx[i]+rx[i+61]);
        gr[i+61]+=.7071067811865475244*(ry[i+61]-ry[i]);
    }
    MODE(i)gr[i]/=sqrt(p->P.Q[i]+1.974);
}
PUB void score(const Table*p,const Jet*A,int l,const double*x,double*y,double threshold){
    REP(i,l){
        const double *z=x+123*i;
        double *o=y+i*18;
        row(p,z,o);
        double a=0.,b=0.;
        REP(j,6){a+=sq(o[1+j]);b+=sq(o[7+j]);}
        if(fmax(a,b)>=threshold){
            Mode gr;
            back(p,z,gr);
            jetrow(A,z,o+13);
            o[17]=norm(gr);
        }else{REP(j,5)o[13+j]=0.;}
    }
}
PUB void single(const Table*p,const double*z,double*g){back(p,z,g);}
