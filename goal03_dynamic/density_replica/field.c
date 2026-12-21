#include "../density_mh_gate/space.h"
typedef struct {
    Plan P;
    double aa,center,term[3],quad0[123];
    int len[4];
    double tri[1500][4],pairs[180][5];
    double ref[6][N];
} Table;
static void rprod(const double *x,const double *y,int i,int j,double *r,double *s){
    *r=x[i]*x[j]-y[i]*y[j];*s=x[i]*y[j]+y[i]*x[j];
}
static void row(const Table *p, const double*z, double*out){
    const Plan* P=&p->P;
    const int*cam=P->cam[p->len[3]];
    Field f,g;Mode x={0},y={0},w={0};
    const double root=1.4142135623730950488;
    x[0]=z[0];
    for(int i=1;i<62;i++){
        x[i]=x[i+61]=z[i]/root;
        y[i+61]=-(y[i]=-z[i+61]/root);
    }
    REP(j,6)w[cam[j]]=z[cam[j]];
    synth(P,z,f);
    double v=0.,r=0.;
    MODE(j){v+=p->quad0[j]*sq(z[j]);if(j)r+=sq(z[j]);}
    double tmp=0.;
    REP(a,p->len[0]){
        const double*t=p->tri[a];
        int i=t[0],j=t[1],k=t[2];
        double re,im;rprod(x,y,i,j,&re,&im);
        tmp+=t[3]*(re*x[k]-im*y[k]);
    }
    double m4=0.;
    ALL(j){
        double u=0.;
        REP(i,6)u+=p->ref[i][j]*w[cam[i]];
        m4+=quad(f[j]+.824);
        g[j]=(cub(u)-cub(f[j]))/6.;
    }
    double a0=z[0]+.824, rad=sqrt(.025*a0*a0+r),ex=fmax(rad-3.5,0.);
    out[0]=.987*(r+sq(a0))+(p->aa-2.974*.824)*a0+tmp-m4/(24.*N)-p->center
           +v+p->term[0]+p->term[1]*z[0]-10.25*(cub(ex)/3+1.75*sq(ex));
    REP(i,6) {
        double A=avg(p->ref[i],g)+p->term[2]*z[cam[i]];
        out[1+i]=A+.425*z[cam[i]];
        out[7+i]=A+.575*z[cam[i]];
    }
    REP(a,p->len[1]){
        const double*t=p->pairs[a];
        int k=t[0],i=t[1],j=t[2];
        double re,im;rprod(x,y,i,j,&re,&im);
        out[1+k]+=root*re*t[3];out[4+k]-=root*im*t[3];
        out[7+k]+=root*re*t[4];out[10+k]-=root*im*t[4];
    }
}
PUB void block(const Table*p,int l,const double*x,double*y){
    REP(i,l)row(p,x+123*i,y+13*i);
}
