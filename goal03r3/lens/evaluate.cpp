/* Static polynomial algebra on real and holomorphic Gaussian directions.
   For extensions reversal i -> 122-i is linear, never complex conjugation. */
#include <math.h>
#include <stdlib.h>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
#define LOOP(j,n) for(int j=0;j<(n);++j)
constexpr int M=123, U=925, K=64;
struct C {
 double r,i;
 C operator+(C b)const{return {r+b.r,i+b.i};}
 C operator-(C b)const{return {r-b.r,i-b.i};}
 C operator*(double s)const{return {r*s,i*s};}
 C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
 C& operator+=(C b){r+=b.r;i+=b.i;return *this;}
};
template<int d> struct P {
 C c[d+1];
 P& operator+=(const P& b){LOOP(k,d+1)c[k]+=b.c[k];return *this;}
 P operator*(double s)const{P out;LOOP(i,d+1)out.c[i]=c[i]*s;return out;}
 template<int e> P<d+e> operator*(const P<e>& b)const{
    P<d+e> out={};LOOP(i,d+1)LOOP(j,e+1)out.c[i+j]+=c[i]*b.c[j];return out;
 }
 template<int e> P<(d>e?d:e)> operator+(const P<e>& b)const{
    P<(d>e?d:e)> out={};LOOP(i,d+1)out.c[i]=c[i];LOOP(i,e+1)out.c[i]+=b.c[i];return out;
 }
 template<int e> auto operator-(const P<e>& b)const{return *this+b*(-1.);}
 void emit(C *dst)const{LOOP(k,d+1)dst[k]=c[k];}
};
template<int d,int e> P<d+e> dot(const P<d>*x,const P<e>*y){
 P<d+e> v={}; LOOP(i,M)v+=x[i]*y[M-1-i]; return v;
}
struct Pair{int i,j,s,f,k;};
struct Config{
 int n,p;const int *freq,*shell;const double *a;
 const Pair *table;const int *ll,*pair,*cuts,*orbit;
};
template<int d> struct Store{
 P<d> x[124],z[124],eps[2];
 P<2*d> xs[U],F[124];
 P<3*d> G[124],D[124],p[124];
 P<4*d> y[124];
 P<8*d> ys[U],ds[U],yy[7750];
 P<12*d> H[124];
 P<2*d> xx[7750];
 P<4*d> dd[7750];
 P<3*d> ff[7750];
};
template<int d>
void build(const Config& c,const C* input,const C* direction,C* values,C* terms,int depth,int order){
 auto w=(Store<d>*)calloc(1,sizeof(Store<d>));
 auto &x=w->x,&z=w->z; auto &eps=w->eps; auto &G=w->G,&D=w->D; auto &F=w->F; auto &H=w->H; auto &y=w->y;
 LOOP(i,M) {
    x[i].c[0]=input[i];z[i].c[0]=input[M+i];
    if constexpr(d){x[i].c[1]=direction[i];z[i].c[1]=direction[M+i];}
 }
 LOOP(i,2){
    eps[i].c[0]=input[2*M+i];
    if constexpr(d)eps[i].c[1]=direction[2*M+i];
 }
 x[M].c[0]=y[M].c[0]={1,0};
 LOOP(k,7626){
    auto e=c.table[k];
    auto v=x[e.i]*x[e.j]*(e.i==e.j?1.:2.);
    w->xs[e.s]+=v;
    if(e.f>=0) F[e.f]+=v*(.01*e.k);
 }
 P<4*d> pot={};
 LOOP(i,M){
    P<3*d> g={};
    LOOP(j,M)g+=w->xs[c.ll[i*M+j]]*x[j];
    G[i]=g*(1./6)+x[i]*(1+c.freq[i]);
    pot+=g*x[122-i]*(1./24);
    D[i]=x[i]*(1000*(1-c.a[i]))-G[i];
    y[i]=x[i]*c.a[i]+z[i]*sqrt(.002)+(D[i]*eps[0]+F[i]*eps[1])*(.001*sqrt(16.));
    w->p[i]=x[i]-G[i]*.001;
 }
 LOOP(k,7626){
    auto e=c.table[k];double m=e.i==e.j?1.:2.;
    w->ys[e.s]+=y[e.i]*y[e.j]*m;
    w->ds[e.s]+=(y[e.i]-x[e.i])*(y[e.j]-x[e.j])*m;
 }
 P<16*d> cubic={};
 P<8*d> quad={};
 P<4*d> pp0={}; P<5*d> pp1={}; P<6*d> pp2={};
 P<24*d> jj0={}; P<22*d> jj1={};
 P<7*d> r0={};P<6*d> r1={};
 P<6*d> mx[10]={},mf[10]={},ff[10]={},xx[10]={};
 LOOP(i,M){
    P<12*d> g={};
    LOOP(j,M)g+=w->ys[c.ll[i*M+j]]*y[j];
    double k=c.freq[i]+1;
    H[i]=g*(1./6)+y[i]*k;
    auto e=y[122-i]-x[122-i];
    cubic+=g*y[122-i]*(-1./24)+(g*(1./6)+G[i]-x[i]*k)*e*.5;
    double q2=(c.freq[i]+2.67010586735269)*(c.freq[i]+2.67010586735269);
    quad+=(x[i]*x[122-i]-y[i]*y[122-i])*(.00025*q2);
    int s=c.shell[i];
    mx[s]+=w->p[i]*w->p[122-i];
    mf[s]+=w->p[i]*F[122-i]*.002+P<6*d>{};
    ff[s]+=F[i]*F[122-i]*1.e-6+P<6*d>{};
    xx[s]+=x[i]*x[122-i]+P<6*d>{};
    r0+=(y[i]-x[i]*c.a[i])*D[122-i]*.5;
    r1+=(y[i]-x[i]*c.a[i])*F[122-i]*.5;
 }
 LOOP(i,M)if(c.freq[i]==9){
    P<20*d> J={};
    LOOP(j,M){
      int k=c.ll[i*M+j];
      J+=w->ds[k]*(x[j]+y[j]*2.)*(1./6.)-w->ys[k]*H[j]*.0005;
    }
    J+=H[i]*(-.001*(1+c.freq[i]))+P<20*d>{};
    pp0+=(G[i]*x[122-i])*(-.002/6);
    pp1+=F[i]*w->p[122-i]*(.002/6);
    pp2+=(G[i]*G[122-i])*(1.e-6/6);
    jj0+=J*(w->p[122-i]+y[122-i])*(.001/6);
    jj1+=J*F[122-i]*(1.e-6/6);
 }
 auto ell=pot+cubic+(dot(G,G)-dot(H,H))*.00025;
 auto dest=[&](int k){return values+k*depth;};
 pot.emit(dest(0));dot(x,x).emit(dest(1));dot(D,D).emit(dest(2));dot(F,F).emit(dest(3));
 dot(D,F).emit(dest(4));r0.emit(dest(5));r1.emit(dest(6));
 ell.emit(dest(7));quad.emit(dest(8));(ell-quad).emit(dest(9));
 auto pwr=pp0+pp2;
 pwr.c[0].r+=.002;
 pwr.emit(dest(10));pp1.emit(dest(11));(ff[1]*(1./6)).emit(dest(12));
 jj0.emit(dest(13));jj1.emit(dest(14));
 LOOP(s,10){
    xx[s].emit(dest(15+s));mx[s].emit(dest(25+s));
    mf[s].emit(dest(35+s));ff[s].emit(dest(45+s));
 }
 // Orbital values Z(x), Z(y)-Z(x), and the two directional derivatives at x.
 LOOP(k,c.p){
    int i=c.pair[2*k],j=c.pair[2*k+1];
    double u=(i==123?1.:1./c.a[i]),v=(j==123?1.:1./c.a[j]);
    w->xx[k]=x[i]*x[j];w->yy[k]=y[i]*y[j];
    w->dd[k]=D[i]*x[j]*u+x[i]*D[j]*v;
    w->ff[k]=F[i]*x[j]*u+x[i]*F[j]*v;
 }
 LOOP(m,c.n){
    P<4*d> b={}; P<16*d> e={}; P<6*d> u={}; P<5*d> v={};
    for(int l=c.cuts[m];l<c.cuts[m+1];l++){
        int i=c.orbit[2*l],j=c.orbit[2*l+1];
        b+=w->xx[i]*w->xx[j];
        e+=w->yy[i]*w->yy[j];
        u+=w->dd[i]*w->xx[j]+w->xx[i]*w->dd[j];
        v+=w->ff[i]*w->xx[j]+w->xx[i]*w->ff[j];
    }
    double f=1./(c.cuts[m+1]-c.cuts[m]);
    C* row=terms+m*order;
    (b*f).emit(row);((e-b)*f).emit(row+4*d+1);
    (u*f).emit(row+20*d+2);(v*f).emit(row+26*d+3);
 }
 free(w);
}
API void evaluate(int n,int deriv,int count,int paircount,const int *freq,const int *shell,
 const double *a,const Pair *table,const int *ll,const int *pair,const int *cuts,const int *orbit,
 const C *x,const C *dx,C *values,C*terms){
 Config cfg={count,paircount,freq,shell,a,table,ll,pair,cuts,orbit};
 if(deriv){
    LOOP(i,n)build<1>(cfg,x+i*248,dx+i*248,values+i*55*25,terms+i*count*35,25,35);
 }else{
    LOOP(i,n)build<0>(cfg,x+i*248,nullptr,values+i*55,terms+i*count*4,1,4);
 }
}
