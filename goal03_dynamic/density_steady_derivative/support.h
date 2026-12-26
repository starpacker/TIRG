/* Include the original shift.h first. X_0=u, y_0=u-.824.
   Inputs are physical, deviation radius in nonzero white variables only. */
#ifndef TIRG_SHIFT_DERIV
#define TIRG_SHIFT_DERIV
#ifndef GRID
#define GRID 16
#endif
typedef struct {double A,JA,J,H;} JetEnd;
typedef struct {JetEnd p[2][GRID+1];double a2,j2,t3;} JetCurve;
typedef ZJet JetMat[6][6];
static inline ZJet jconj(ZJet x){return (ZJet){x.r,-x.i};}
static inline void jouter(ZJet*c,ZJet a,ZJet b){
    c->r+=a.r*b.r+a.i*b.i;
    c->i+=a.i*b.r-a.r*b.i;
}
static JetEnd jet_end(JetMat G[5],const double*v,double zero){
    const double y=zero-.824;
    ZJet b[6];double a=0.,l=0.;
    REP(i,3){
        double x=v[i]+y*(v[9+i]+y*v[18+i]),z=v[i+3]+y*(v[12+i]+y*v[21+i]);
        b[i]=(ZJet){x*.7071067811865475244,-z*.7071067811865475244};
        b[3+i]=jconj(b[i]);a+=x*x+z*z;
    }
    JetMat R;
    REP(i,6)REP(j,i+1){
        ZJet u=G[4][i][j];
        for(int h0=3;h0>=0;h0--){
            u.r=G[h0][i][j].r+y*u.r;
            u.i=G[h0][i][j].i+y*u.i;
        }
        if(i==j)u.i=0.;
        R[i][j]=u;R[j][i]=jconj(u);
        ZJet v0=jpair(jconj(b[i]),b[j]);
        l+=(i==j?1.:2.)*(v0.r*u.r-v0.i*u.i);
    }
    /* Upper bounds on |A|, |J^* A|, ||J||, ||H||/2. */
    a=sqrt(a);
    double j=shiftspec(R)+.00025;
    double ja=sqrt(fmax(l,0.))+.00025*a+.00032*j;
    a+=.00032;
    return (JetEnd){a,fmin(ja+1.e-7,a*j+1.e-7),j,v[7]+fabs(y)*v[16]+1.e-7};
}
static void jet_curve(const Shift*A,const double*z,const int*cam,const double*v,JetCurve*out){
    ZJet y[123];y[0]=(ZJet){1.,0.};
    for(int i=1;i<=61;i++){
        y[i]=(ZJet){.7071067811865475244*z[i],-.7071067811865475244*z[61+i]};
        y[i+61]=jconj(y[i]);
    }
    ZJet D[3][3][6][123]={0};
    REP(i,A->len[0]){
        const int*L=A->row[i];int p=L[3],q=L[4],r=L[5];
        ZJet a=jpair(y[q],y[r]),b=jpair(y[p],y[r]),c=jpair(y[p],y[q]);
        REP(s,3){
            ZJet *u=D[s][L[1]][L[0]];
            double t=A->coeff[i][s];
            shiftadd(u+p,t,a);
            if(L[2]>1)shiftadd(u+q,t,b);
            if(L[2]>2)shiftadd(u+r,t,c);
        }
    }
    REP(s,3){
        REP(l,3)REP(i,3)for(int k=1;k<123;k++){
            ZJet *u=D[s][l][i]+k;
            u->r*=A->white[k];u->i*=A->white[k];
            D[s][l][i+3][(k-1+61)%122+1]=jconj(*u);
        }
        JetMat G[5]={0};
        REP(i,6)REP(j,i+1){
            ZJet (*u)[123]=D[s][0],(*w)[123]=D[s][1],(*d)[123]=D[s][2];
            for(int k=1;k<123;k++){
                jouter(&G[0][i][j],u[i][k],u[j][k]);
                jouter(&G[1][i][j],u[i][k],w[j][k]);
                jouter(&G[1][i][j],w[i][k],u[j][k]);
                jouter(&G[2][i][j],w[i][k],w[j][k]);
            }
            jouter(&G[2][i][j],u[i][cam[j]],d[j][cam[j]]);
            jouter(&G[2][i][j],d[i][cam[i]],u[j][cam[i]]);
            jouter(&G[3][i][j],w[i][cam[j]],d[j][cam[j]]);
            jouter(&G[3][i][j],d[i][cam[i]],w[j][cam[i]]);
            if(i==j)jouter(&G[4][i][j],d[i][cam[i]],d[j][cam[j]]);
        }
        const double*a=v+27*s;
        double r2=0.;REP(j,6)r2+=sq(a[18+j]);
        out[s].a2=sqrt(r2)+3.e-6;
        out[s].j2=a[24];out[s].t3=a[8];
        REP(l,2)REP(j,GRID+1)out[s].p[l][j]=jet_end(G,a,(l?-8.:8.)*j/GRID);
    }
}
static inline double jet_radius(const JetEnd*p,double r,double t3){
    return sqrt(sq(p->A)+r*(2*p->JA+r*sq(p->J)))+sq(r)*(p->H+r*t3)+1.e-7;
}
static void jet_cell(const JetCurve*out,int side,double r,int len,double*result){
    int step=len/GRID;
    const double c=64./(GRID*GRID)*(out->a2+r*out->j2);
    double left=jet_radius(out->p[side],r,out->t3);
    REP(i,GRID){
        double right=jet_radius(out->p[side]+i+1,r,out->t3);
        double last=left;
        REP(j,step){
            double t=(j+1.)/step;
            double q=(1.-t)*left+t*right+t*(1.-t)*c;
            result[i*step+j]=fmax(q,last)+.25*c/(step*step)+1.e-7;
            last=q;
        }
        left=right;
    }
}
#endif
