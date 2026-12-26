#define cost coarse_cost
#include "price.c"
#undef cost
/* Keep the same perturbed visible power in every term of Lf. */
typedef struct {double pl,ph,a0,a1,b1,b2;} Joint;
static void joint_cost(const LowMode*v,double r,int s,Joint*out) {
    double a=sqrt(v->s)+1e-8,b=sqrt(v->p)+1e-8;
    LowMode w=*v;
    double R=r+1e-8,du,dd,de,eta=1.e-11;
    w.gu+=eta*(30.*a*a+15.*a);
    w.gd+=eta*100.*a*a;
    w.ge+=eta*600.*a*a*(1.+a);
    w.kz+=eta*300.*a;
    w.z4+=eta*100.*a*a;
    w.yz+=eta*100.*a*b;
    low_radius(&w,R,&du,&dd,&de);
    du=du*(1.+1e-9)+eta*(10.+40.*a)*a*a+1e-13;
    dd=dd*(1.+1e-9)+eta*100.*a*a*b+1e-13;
    de=de*(1.+1e-9)+eta*600.*a*a*b*(1.+a)+1e-13;
    double sl=sq(fmax(0.,sqrt(v->s)-.289*R)),jl=sq(fmax(0.,sqrt(v->j)-.86627*R));
    out->pl=sq(fmax(0.,sqrt(v->p)-.289*R));
    out->ph=sq(b+.289*R);
    out->a0=32.+4.*(v->e+de-jl)+1.e-7;
    out->a1=2.*(dd-s*v->d)+1.e-8;
    out->b1=8.*(s*v->u+du)+1.e-8;
    out->b2=-48.-4.*sl+1.e-8;
}
static double linear(double a,double l,double u){return a*(a>0.?u:l);}
static double range_fee(const Joint*J,double l,double h){
    double a=linear(J->a0+linear(J->a1,l,h),sq(l),sq(h))+1e-8;
    double b=56.+linear(J->b1,l,h)+J->b2*sq(l)-(10./3.)*quad(l)+1e-8;
    double q=b<0.?low_quadmax(a,-b,J->pl,J->ph):
               fmax(J->pl*(a+b*J->pl),J->ph*(a+b*J->ph));
    return linear(q+1e-5,cub(sq(l)),cub(sq(h)))/16.;
}
static double near_log(const double*C,double l,double h){
    return C[0]+linear(C[1],l,h)+linear(C[2],sq(l),sq(h))
        +linear(C[3],cub(l),cub(h))+C[4]*quad(l)+1e-6;
}
#define CELLS 128
typedef struct {double a[CELLS],b[CELLS],m[CELLS];} Env;
static void init(Env*P,const double* v,int s,const Quadrature*J){
    double last=0.,w=powtwo(v+18);
    for(int j=0;j<=CELLS;j++){
        double y=s*(8.*j/CELLS)-.824;
        double b=0.;
        REP(i,6)b+=sq(v[i]+y*(v[9+i]+y*v[18+i]));
        b=sqrt(b);
        if(j){
            int t=j-1;
            P->a[t]=fmax(last,b)+sq(8./CELLS)*w/4.+1e-7;
            P->b[t]=fmax(fabs(y),fabs(y-s*8./CELLS))+1e-10;
            double mass=0.;
            REP(k,SUB/CELLS)mass+=J->mass[s>0?0:1][t*(SUB/CELLS)+k];
            P->m[t]=mass;
        }
        last=b;
    }
}
static double around(const Env*e,const double*v,const Fee*row,const Quadrature*J,
    const LogPoly*W,const LowMode*U){
    double r=row->r+1e-9,total=0.,d[3];
    REP(k,3){
        const double*p=v+k*9;
        d[k]=3e-6+r*(p[6]+r*(p[7]+r*p[8]));
    }
    REP(ix,2){
        const Env*H=e+ix;
        int s=ix?-1:1;
        double c[5];
        Joint M;
        joint_cost(U,r,s,&M);
        log_up(W,r,s,c);
        c[0]-=row->lc;
        REP(j,CELLS){
            double lo=8.*j/CELLS,hi=8.*(j+1)/CELLS,u=H->b[j];
            double a=H->a[j]+d[0]+u*(d[1]+u*d[2]);
            double b=quad(a)+row->L*near_log(c,lo,hi)+row->tau*range_fee(&M,lo,hi);
            total+=sq(fmax(b+1.e-5,0.))*H->m[j];
        }
        /* At u>=8, drop the entropy debit, let u/8 scale A quadratically. */
        double bound=powtwo(v)+d[0]+9*(powtwo(v+9)+d[1])+81*(powtwo(v+18)+d[2]);
        double tail=quad(bound)+row->tau*quad(8.)*(sq(8.)*M.ph*(56.+8.*fabs(M.b1))*M.ph
            +quad(8.)*M.ph*(fabs(M.a0)+8.*fabs(M.a1)))/16.;
        total+=sq(tail+1.)*J->tail[ix];
    }
    return total*(1+1.e-9)+1.e-23;
}
PUB void cost(const Table* p,const Shift*A,const Quadrature*J,int count,const double*z,int nfees,const Fee*fees,double*result){
    REP(k,count){
        const double*x=z+123*k;
        double*out=result+k*nfees*3;
        if(!(norm(x)<=9.99&&x[0]==0.)){
            REP(j,3*nfees)out[j]=INFINITY;
            continue;
        }
        LowMode u;
        LogPoly w;
        double v[81];
        low_mode(p,x,&u);logpoly(p,x,&w);shiftrow(A,x,v);
        REP(i,3){
            Env h[2];
            init(h,v+27*i,1,J);init(h+1,v+27*i,-1,J);
            REP(j,nfees)out[3*j+i]=around(h,v+27*i,fees+j,J,&w,&u);
        }
    }
}
