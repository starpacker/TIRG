/* Conditional MH gate response of the hidden forcing.
 * Four independent static Gaussian centers per vector. No proposal samples. */
#include <math.h>
#include <stddef.h>
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
typedef double v4 __attribute__((vector_size(32)));
#define F(i,n) for(int i=0;i<n;++i)
#define N 1458
#define h .001
#define sig .04472135954999579393
#define B .246
#define C 12.99
#define J2 408471.
#define J3 28106151.
#define J4 2042004183.
#define I3(i,j,k,a,b) (((i)*(a)+(j))*(b)+(k))
#define ZERO ((v4){0.,0.,0.,0.})
#define SUM(a,b) a+=b
#define z2(x) ((x)*(x))
#define z3(x) ((x)*(x)*(x))
#define z4(x) z2(z2(x))
typedef struct {double row[2][9][7]; double q[123],leg[8][123]; int idx[123];} plan;
static void expand(const plan*P,const v4*x,v4*y){
    v4 tab[343]={0},a[9*49],b[9*9*7];
    F(i,123)tab[P->idx[i]]=x[i];
    F(g,2){
        const double (*u)[7]=P->row[g];
        F(i,9)F(l,49){
            v4 r=ZERO;
            F(k,7)r+=u[i][k]*tab[k*49+l];
            a[i*49+l]=r;
        }
        F(i,9)F(j,9)F(l,7){
            v4 r=ZERO;
            F(k,7)r+=u[j][k]*a[I3(i,k,l,7,7)];
            b[I3(i,j,l,9,7)]=r;
        }
        F(i,81)F(j,9){
            v4 r=ZERO;
            F(k,7)r+=u[j][k]*b[i*7+k];
            y[729*g+i*9+j]=r;
        }
    }
}
static void project(const plan*P,const v4*y,v4*x){
    v4 tab[343]={0},a[9*49],b[9*9*7];
    F(g,2){
        const double (*u)[7]=P->row[g];
        F(i,81)F(j,7){
            v4 r=ZERO;
            F(k,9)r+=u[k][j]*y[729*g+i*9+k];
            b[i*7+j]=r;
        }
        F(i,9)F(j,7)F(l,7){
            v4 r=ZERO;
            F(k,9)r+=u[k][j]*b[I3(i,k,l,9,7)];
            a[I3(i,j,l,7,7)]=r;
        }
        F(j,7)F(l,49){
            v4 r=ZERO;
            F(k,9)r+=u[k][j]*a[k*49+l];
            tab[j*49+l]+=r;
        }
    }
    F(i,123)x[i]=tab[P->idx[i]]/(double)N;
}
static v4 vr(v4 x){F(i,4)x[i]=sqrt(x[i]);return x;}
static v4 va(v4 x){F(i,4)x[i]=fabs(x[i]);return x;}
static v4 vmax(v4 x,v4 y){F(i,4)x[i]=fmax(x[i],y[i]);return x;}
static v4 vmin(v4 x,v4 y){F(i,4)x[i]=fmin(x[i],y[i]);return x;}
static v4 ip(const v4*x,const v4*y){
    v4 r=ZERO;
    F(i,123)r+=x[i]*y[i];
    return r;
}
static void apply(const plan*P,const v4*x,v4*y){F(i,123)y[i]=P->q[i]*x[i];}
typedef struct {
    v4 X[N],M[N],R[N],T[N],V[N],W[N],Y[N],U[N],Z[N];
    v4 m[123],c[123],f[123];
    v4 s,tbar,sd,t6,t8,phi,phi2,h6,clock,z6,Q6;
} store;
static void shared(const plan*P,const v4*x,store*S,v4*o){
    v4 q[123],a[123],b[123];
    v4 *X=S->X,*M=S->M,*R=S->R,*T=S->T,*V=S->V,*W=S->W,*Y=S->Y,*U=S->U,*Z=S->Z;
    v4 *m=S->m,*c=S->c,*f=S->f;
    expand(P,x,X);apply(P,x,q);expand(P,q,R);
    v4 v4x=ZERO;
    F(i,N){
        T[i]=z2(X[i]);W[i]=X[i]*(R[i]-X[i]);V[i]=T[i]*X[i];
        v4x+=z2(T[i]);
    }
    o[0]=.3*ip(x,x)-v4x/(24.*N);
    project(P,T,a);project(P,W,b);
    F(i,123)f[i]=.01*(2*b[i]-(P->q[i]-1)*a[i]);
    v4 power=ip(f,f);
    v4 factor=vr((ZERO+.0005)/vmax(ZERO+1.,power*(.016/.55)));
    F(i,123)f[i]*=factor;
    S->clock=o[1]=ip(f,f);
    project(P,V,b);
    F(i,123){b[i]=q[i]+b[i]/6.;m[i]=x[i]-h*b[i];}
    v4 gg=ip(b,b);
    expand(P,m,M);apply(P,m,q);expand(P,q,R);
    v4 t4=ZERO,t6=ZERO,t8=ZERO,avg=ZERO,off=ZERO;
    v4 p=ZERO,p2=ZERO,m2=ip(m,m);
    double cv=h*h*C-h*B,vf=z4(h)*816.942+z2(h)*B-2*z3(h)*C;
    F(i,N){
        v4 z=M[i],r=z*z,t=r+B,u=z*(r+3*B),d=z-X[i];
        v4 l=z4(z)+6*B*r+3*B*B;
        T[i]=t;
        V[i]=u;
        t4+=l;
        t6+=z3(r)+15*B*z2(r)+45*B*B*r+15*z3(B);
        t8+=z4(r)+28*B*z3(r)+210*z2(B)*z2(r)+420*z3(B)*r+105*z4(B);
        avg+=R[i]*u+3*C*t;
        off+=(z+X[i])*z3(d)+6*B*z*d+3*B*B;
        U[i]=h*(R[i]*t+2*C*z)/4.-(2*u-3*X[i]*t+z3(X[i]))/12.;
        v4 phi=h*h*R[i]-h*d;
        p+=z*phi+cv;
        p2+=Y[i]=t*(phi*phi+vf)+4*z*phi*cv+2*cv*cv;
        W[i]=l;
    }
    t4/=N;t6/=N;t8/=N;p/=N;p2/=N;
    v4 mu=h*(ip(q,q)+816.942-gg)/4.+h*avg/(12.*N)-off/(24.*N);
    project(P,U,a);project(P,V,b);expand(P,b,V);
    F(i,123)c[i]=sig*(a[i]+P->q[i]*(h*q[i]/2.+h*b[i]/12.));
    S->s=vr(ip(c,c));
    S->tbar=m2+B;
    S->t6=t6;S->t8=t8;
    v4 t2=ZERO,maxm=ZERO,s6=ZERO;
    F(i,N){
        maxm=vmax(maxm,va(M[i]));
        Z[i]=T[i]*V[i]+.012*123*S->tbar*M[i];
        s6+=z2(Z[i]);t2+=z2(T[i]-S->tbar);
    }
    S->sd=vr(t2/N);
    S->z6=h*t6/144.;
    S->Q6=h*sig/24.*(vr(s6/N)+.012*123*maxm*S->sd+.000024*7009*vr(m2));
    S->h6=h*h*sqrt(123.)*(vr(t8)/4.+3.331*vr(vr(t4))*vr(t6)/6.);
    v4 width=z2(h)*sqrt(J2)*vr(t4)+vr(123*p2);
    v4 cross=z2(h)*(z2(h)*J3*S->tbar+J2*p);
    v4 beta=vr((z4(h)*J4+2*cross+width*width)/2.);
    o[2]=mu;o[3]=S->s;o[4]=beta;o[5]=S->z6;o[6]=S->Q6;o[7]=S->h6;
}
static v4 direction(const plan*P,store*S,v4*d,v4*L){
    v4 q[123];
    expand(P,d,S->U);
    apply(P,d,q);expand(P,q,L);
    v4 r=ZERO,u=ZERO,v=ZERO,p=ZERO;
    F(i,123)r+=z2(P->q[i]*q[i]);
    F(i,N){
        u+=S->W[i]*z2(S->U[i]);
        v+=S->W[i]*z2(L[i]);
        p+=S->Y[i]*z2(S->U[i]);
    }
    return h*h*(vr(r)+(82*vr(u/N)+vr(v/N))/2.)+vr(p/N)+S->h6*vr(ip(d,d));
}
static void details(const plan*P,store*S,v4*L,v4*o){
    v4 d[123];
    F(i,123)d[i]=S->c[i]/vmax(S->s,ZERO+1.e-12);
    o[8]=direction(P,S,d,L);
    v4 a=ZERO,b=ZERO,k=ZERO;
    F(i,N){
        v4 t=sig*S->U[i],u=sig*L[i],m=S->M[i],q=S->R[i],x=S->X[i];
        a+=h*z2(u)/4.+h*((m*q+C)*z2(t)+u*t*S->T[i])/4.-(S->T[i]-m*x)*z2(t)/4.;
        b+=(h*(q*z3(t)+3*m*u*z2(t))-(2*m-x)*z3(t))/12.;
        k+=h*u*z3(t)/12.-z4(t)/24.;
    }
    o[9]=a/N;o[10]=b/N;o[11]=k/N;
    F(arm,2){
        F(i,123)d[i]=S->f[i];
        F(j,8){
            if((j>>1)==(arm?2:3))continue;
            v4 amp=ZERO;
            F(i,123)amp+=P->leg[j][i]*S->f[i];
            F(i,123)d[i]-=P->leg[j][i]*amp;
        }
        v4 n=ip(d,d);
        o[12+4*arm]=n;
        o[13+4*arm]=direction(P,S,d,L);
        v4 m=ZERO,err=ZERO;
        F(i,N){
            m+=S->Z[i]*S->U[i];
            err+=z2(S->M[i]*S->U[i]);
        }
        o[14+4*arm]=ip(S->c,d)+h*sig/24.*m/N;
        o[15+4*arm]=h*sig/24.*(.012*123*S->sd*vr(err/N)+.000024*7009*vr(n*(S->tbar-B)));
    }
}
PUB void scan(int n,const plan*P,const v4*x,v4*o,store*S,v4*L){
    F(i,n){
        shared(P,x,S,o);
        details(P,S,L,o);
        o+=20;x+=123;
    }
}
