/* Include ../density_replica/field.c or score.c first. z[0] is ignored.
   u >= 0, t = X0 = sign*u. Coefficients returned in increasing powers.
   Nonzero modes ||z|| <= 10 and displacement ||sqrt(q) h|| <= r <= 8.5.
   Arithmetic assumptions, table verifier and polynomial bound in PROOF.md. */
#ifndef TIRG_STEADY_LOGPOLY
#define TIRG_STEADY_LOGPOLY
typedef struct {
    double c[5],base2,s,v;
    double d[6],g[2][2];
} LogPoly;
static const double lp_shell[10][6]={
 {0.,0.,0.,0.,0.,0.},
 {0.,.005689,.026405,0.,.067213,.103614},
 {.006261,.005673,.014530,.059054,.047577,.100206},
 {0.,.006608,.012076,0.,.063920,.086657},
 {.001035,.004965,.015417,.041758,.044604,.089050},
 {0.,.002344,.018961,0.,.050424,.080924},
 {0.,.002495,.020039,0.,.045434,.076549},
 {0.,0.,0.,0.,0.,0.},
 {0.,.001957,.023309,0.,.036983,.068109},
 {0.,.005248,.026408,0.,.031803,.067461}
};
static const double lp_cube[6]={.000456,.000549,.002545,.004300,.006476,.009983};
static void logpoly(const Table*p,const double*z,LogPoly*out){
    const double b=.824,w=.7071067811865475244;
    Mode re={0},im={0},rx={0},ry={0},x={0},jv={0},f2,f3;
    Field f,y2,y3;
    for(int i=1;i<62;i++){
        x[i]=z[i];x[i+61]=z[i+61];
        re[i]=re[i+61]=w*x[i];
        im[i+61]=w*x[i+61];im[i]=-im[i+61];
    }
    double T=0.,t0=0.;
    REP(a,p->len[0]){
        const double*l=p->tri[a];
        const int i=l[0],j=l[1],k=l[2];
        if(!k){t0=l[3];continue;}
        if(!i){jv[j]=jv[k]=.5*l[3];continue;}
        REP(c,3){
            int u=l[c],v=l[(c+1)%3],d=l[(c+2)%3];
            double r,s;rprod(re,im,u,v,&r,&s);
            if(!c)T+=l[3]*(r*re[d]-s*im[d]);
            rx[d]+=l[3]*r;ry[d]-=l[3]*s;
        }
    }
    synth(&p->P,x,f);
    double m3=0.,m4=0.;
    ALL(i){
        double v=f[i],v2=sq(v);
        y2[i]=-.5*v2;y3[i]=-v2*v/6.;
        m3+=v2*v;m4+=sq(v2);
    }
    proj(&p->P,y2,f2);proj(&p->P,y3,f3);
    double s=0.,v=0.,q2=0.,d1=0.,d[6]={0},a[2]={0},c[2]={0};
    for(int i=1;i<123;i++){
        double q=p->P.Q[i]+1.974,t=sq(x[i]);
        int j=(int)(p->P.Q[i]-1)/9,h0=(j>1);
        s+=t;v+=t/q;q2+=p->quad0[i]*t;d1+=jv[i]*t;
        REP(l,6)d[l]+=sq(lp_shell[j][l])*t;
        double dg=i<=61?w*(rx[i]+rx[i+61]):w*(ry[i]-ry[i-61]);
        double g0=f3[i]+dg+2*(.987+p->quad0[i]-b*jv[i])*x[i];
        double g1=f2[i]+2*jv[i]*x[i];
        a[h0]+=sq(g0)/q;c[h0]+=sq(g1)/q;
    }
    const double z2=p->quad0[0],lin=p->term[1];
    out->c[0]=.987*s+q2-b*d1+T-m4/(24.*N)-p->center+p->term[0]-b*lin+sq(b)*z2-cub(b)*t0;
    out->c[1]=p->aa-2.974*b+d1-m3/(6.*N)+lin-2*b*z2+3*sq(b)*t0;
    out->base2=.987+z2-3*b*t0;
    out->c[2]=out->base2-.25*s;
    out->c[3]=t0;
    out->c[4]=-1./24.;
    out->s=s;out->v=v;
    REP(i,6)out->d[i]=sqrt(d[i])+1e-10;
    REP(i,2){
        out->g[0][i]=sqrt(a[i])+5e-8;
        out->g[1][i]=sqrt(c[i])+5e-8;
    }
}
/* Joint linear + quadratic support on a disk. */
static inline double lp_support(const LogPoly *a,double r,int i){
    const int j=3*i;
    const double A=a->g[i][0],B=a->g[i][1],L=sqrt(sq(A)+sq(B));
    const double x=(a->d[j]+r*lp_cube[j]+(i?.000410:.08151))*sq(r)+.5*r*sq(A)/L;
    const double y=(a->d[j+1]+r*lp_cube[j+1])*sq(r)+.5*r*A*B/L;
    const double w=(a->d[j+2]+r*lp_cube[j+2]+(i?.000713:.04712))*sq(r)+.5*r*sq(B)/L;
    return .5*r*L+.5*(x+w+sqrt(sq(x-w)+4*sq(y)));
}
static void log_up(const LogPoly*a,double r,int sign,double*coeff){
    coeff[0]=a->c[0]+lp_support(a,r,0)+4e-7;
    coeff[1]=sign*a->c[1]+lp_support(a,r,1)+4e-7;
    double s=fmax(a->s-r*sqrt(a->v)-1e-10,0.);
    coeff[2]=a->base2-.25*sq(s)/(a->s+1e-10)+1e-9;
    coeff[3]=sign*a->c[3]+1e-12;
    coeff[4]=-.04166666666666666;
}
#endif
