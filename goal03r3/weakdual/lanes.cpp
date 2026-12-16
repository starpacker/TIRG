/* Static complex-line coefficient engine. No physical proposal is constructed. */
#include <math.h>
#include <stdlib.h>
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
#define REP(i,n) for(int i=0;i<(n);++i)
constexpr int M=123,L=925,T=64;
typedef double V __attribute__((vector_size(32),aligned(8)));
struct C {
 V r,i;
 C operator+(C b)const{return {r+b.r,i+b.i};}
 C operator-(C b)const{return {r-b.r,i-b.i};}
 C operator*(double s)const{return {r*s,i*s};}
 C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
 C& operator+=(C b){r+=b.r;i+=b.i;return *this;}
};
inline V abs2(C v){return v.r*v.r+v.i*v.i;}
template<int n> struct P{
 C c[n+1];
 void shift(double v){c[0].r+=v;}
 P& operator+=(const P& b){REP(k,n+1)c[k]+=b.c[k];return *this;}
 P operator*(double s)const{P out;REP(i,n+1)out.c[i]=c[i]*s;return out;}
 template<int m> P<n+m> operator*(const P<m>& b)const{
   P<n+m> out={};REP(i,n+1)REP(j,m+1)out.c[i+j]+=c[i]*b.c[j]; return out;
 }
 template<int m> P<(n>m?n:m)> operator+(const P<m>& b)const{
   P<(n>m?n:m)> out={};REP(i,n+1)out.c[i]=c[i];REP(i,m+1)out.c[i]+=b.c[i];return out;
 }
 template<int m> auto operator-(const P<m>& b)const{return *this+b*(-1.);}
};
template<int n,int m> P<n+m> dot(const P<n>*x,const P<m>*y){
 P<n+m> out={};
 REP(i,M)out+=x[i]*y[122-i];
 return out;
}
struct Pair{int i,j,s,f,k;};
struct View{int i,j,f,row;double mul;};
struct Task{const int *K;const Pair*tab;const int*ll;int rows,ntri,basis;const View*tri;const double *coe,*right,*diag,*lap,*z,*radial;};
constexpr int R=16;
template<int d> struct Space{
 P<2*d> xx[L],yy[L],dd[L],F[M],B[M];
 P<d>X[M],Y[M];
 P<3*d> G[M],H[M],D[M],p[M],r[M];
 P<5*d> J[M];
 P<4*d> U[M];
 P<2*d> gx[R][M],gy[R][M],av[R][M];
};
template<int d>
void eval(const Task& a,const C *x,const C *dx,const C*y,const C *dy,V *values,V *meta,Space<d>*w){
 *w={};
 auto &X=w->X,&Y=w->Y;
 auto &F=w->F,&B=w->B;
 auto &G=w->G,&H=w->H,&D=w->D,&p=w->p,&r=w->r;
 auto &J=w->J;auto &U=w->U;
 REP(i,M){
  X[i].c[0]=x[i];Y[i].c[0]=y[i];
  if constexpr(d){X[i].c[1]=dx[i];Y[i].c[1]=dy[i];}
 }
 REP(k,a.rows){
  auto e=a.tab[k];
  auto xx=X[e.i]*X[e.j];
  auto yy=Y[e.i]*Y[e.j];
  auto dd=(Y[e.i]-X[e.i])*(Y[e.j]-X[e.j]);
  double m=e.i==e.j?1.:2.;
  w->xx[e.s]+=xx*m; w->yy[e.s]+=yy*m;w->dd[e.s]+=dd*m;
  if(e.f>=0){F[e.f]+=xx*(.01*e.k*m);B[e.f]+=yy*(.01*e.k*m);}
 }
 V ell={},ux={},dm={},ws={};
 REP(i,M){
  P<3*d> g={},h={};
  REP(j,M){
   int s=a.ll[i*M+j];
   g+=w->xx[s]*X[j];h+=w->yy[s]*Y[j];
  }
  double k=a.K[i]+1;
  G[i]=g*(1./6)+X[i]*k;H[i]=h*(1./6)+Y[i]*k;
  p[i]=Y[i]-X[i]+G[i]*.001;r[i]=X[i]-Y[i]+H[i]*.001;
  ux+=(g.c[0]*x[122-i]).r/24;
  ell+=((g.c[0]+h.c[0])*(y[122-i]-x[122-i])).r/12+
      .00025*(abs2(G[i].c[0])-abs2(H[i].c[0]))+((g.c[0]*x[122-i]).r-(h.c[0]*y[122-i]).r)/24;
  dm+=abs2(x[i]*(1000*(1-sqrt(1-.002*(k+1))))-G[i].c[0]);
  ws+=abs2(x[i])*.5;
 }
 REP(i,M){
  REP(j,M){
   int s=a.ll[i*M+j];
   J[i]+=w->dd[s]*(X[j]+Y[j]*2.)*(1./6.)-w->yy[s]*H[j]*.0005;
   U[i]+=w->yy[s]*B[j]*.5;
  }
  J[i]+=H[i]*(-.001*(1+a.K[i])) + P<5*d>{};
  U[i]+=B[i]*(1.+a.K[i]) + P<4*d>{};
 }
 P<7*d> ctrl0={},ctrl1[53]={};
 REP(k,a.ntri){
  auto v=a.tri[k];int i=v.i,j=v.j,f=v.f;
  auto xx=X[i]*X[j];auto yy=Y[i]*Y[j];
  auto av=(xx+yy+(X[i]+Y[i])*(X[j]+Y[j]))*.5;
  auto mi=X[i]-G[i]*.001;
  auto mj=X[j]-G[j]*.001;
  auto am=(xx+mi*mj+(X[i]+mi)*(X[j]+mj))*.5;
  auto diff=yy-mi*mj;
  if(f==61)diff.shift(-.002);
  double q=a.K[f]+2.67010586735269;
  auto px=X[122-f]*q;
  ctrl0+=(px*diff+p[122-f]*yy*(.5*q))*(v.mul*.01*(a.K[i]+a.K[j]-a.K[f]));
  ctrl1[v.row]+=px*(av-am)*v.mul;
  D[f]+=(Y[i]*B[j]+Y[j]*B[i])*(v.mul*.01*(a.K[i]+a.K[j]-a.K[f]));
  auto coeff=a.coe+v.row*a.basis;
  REP(l,a.basis){
   double c=coeff[l]*v.mul;
   w->gx[l][f]+=xx*(3*c);
   w->gy[l][f]+=yy*(3*c);
   w->av[l][f]+=av*c;
  }
 }

 V gate={},active={};
 REP(i,4){
  active[i]=ell[i]<0;
  gate[i]=exp(ell[i]<0?ell[i]:0.);
  meta[0][i]=exp(ws[i]-ux[i]);meta[1][i]=sqrt(dm[i]);meta[2][i]=ell[i];
 }
 for(int k=3;k<7;++k)meta[k]=V{};
 REP(i,M){
   double q=a.K[i]+2.;
   meta[3]+=abs2(x[i]*q-G[i].c[0])/q;
 if constexpr(d){
     meta[4]+=abs2(dx[i]*(1000*(1-sqrt(1-.002*q)))-G[i].c[1]);
     meta[5]+=abs2(G[i].c[2]);
     meta[6]+=abs2(G[i].c[3]);
   }
 }
 for(int k=3;k<7;++k)REP(l,4)meta[k][l]=sqrt(meta[k][l]);
 if constexpr(d){
    auto ellv=(dot(G,G)-dot(H,H))*.00025;
    REP(i,M){
       auto gx=G[i]-X[i]*(a.K[i]+1.);
       auto hy=H[i]-Y[i]*(a.K[i]+1.);
       ellv+=(gx+hy)*(Y[122-i]-X[122-i])*.5+gx*X[122-i]*.25-hy*Y[122-i]*.25+P<6>{};
    }
    REP(i,7){V u=abs2(ellv.c[i]);REP(l,4)meta[7+i][l]=sqrt(u[l]);}
 }
 auto sx=dot(p,F)*.5,sy=dot(r,B)*.5;
 auto ax=dot(F,F)*.00025,ay=dot(B,B)*.00025;
 auto b1=(dot(B,U)*.001+dot(D,r))*(-.5);
 auto b2=dot(B,D)*.0005;
 auto b00=(dot(G,B)+dot(H,B))*.5;
 auto b01=dot(J,B)*(-.5);
 auto bx=dot(J,F)*.5;
 auto p2x=sx*sx*.5-ax,p2y=sy*sy*.5-ay;
 auto p3x=sx*sx*sx*(1./6)-ax*sx,p3y=sy*sy*sy*(1./6)-ay*sy;
 auto qo=p2x*(1./3),po=p2y*(1./3);
 qo.shift(1);po.shift(1);
 auto qe=sx*.5+p3x*.25,pe=sy*.5+p3y*.25;
 auto pbo=sy*b1*(1./3)+b2*(1./3);
 auto pbe=b1*.5+(p2y*b1+sy*b2)*.25;
 P<3*d> ux0[R],uy0[R];
 P<5*d> pa[R];
 P<7*d> pb[R];
 P<4*d> py[R];
 REP(l,a.basis){
  ux0[l]=dot(w->gx[l],X)*(1./3);
  uy0[l]=dot(w->gy[l],Y)*(1./3);
  pa[l]=dot(w->av[l],G)*(-1);
  pb[l]=dot(w->av[l],J);
  py[l]=dot(w->gy[l],B);
 }
 P<3*d> score[T+1];
 REP(t,T+1){
  score[t]=X[61]*a.diag[t]+P<3*d>{};
  REP(l,a.basis)score[t]+=ux0[l]*a.right[l*65+t];
 }
 P<4*d> gram[R][R];
 REP(j,a.basis)for(int l=0;l<=j;l++){
   gram[j][l]=dot(w->av[j],w->gy[l]);
   if(l!=j)gram[j][l]+=dot(w->av[l],w->gy[j]);
 }
 REP(t,T){
  double diag=a.diag[t],lap=a.lap[t];
  auto u=score[t];
  P<3*d> v=Y[61]*diag+P<3*d>{};
  P<5*d> bg=(X[61]+Y[61]*2.)*(lap/3)-G[61]*diag+P<5*d>{};
  P<7*d> jg=J[61]*diag+P<7*d>{};
  P<4*d> df=B[61]*diag+P<4*d>{},grad={};
  grad.shift(diag*diag);
  REP(j,a.basis){
   double c=a.right[j*65+t];
   v+=uy0[j]*c;bg+=pa[j]*c;jg+=pb[j]*c;df+=py[j]*c;
   grad+=(w->av[j][61]+w->gy[j][61])*(c*diag)+P<4*d>{};
   for(int l=0;l<=j;l++)grad+=gram[j][l]*(c*a.right[l*65+t]);
  }

  // Weakdual trial uses additive centered quadratic d and H1 through H4.
  P<2*d> dxr={},dyr={},dxp={};
  P<4*d> drg={};
  P<6*d> drj={};
  P<3*d> drf={};
  REP(i,M){
    int k=122-i;
    double r=a.radial[t*M+i],s=a.radial[(t+1)*M+i];
    double inv=1./(a.K[i]+2.67010586735269);
    auto mx=X[i]*X[k],my=Y[i]*Y[k];
    mx.shift(-inv);my.shift(-inv);
    dxr+=mx*r;dyr+=my*r;dxp+=mx*s;
    auto da=(X[i]+Y[i])*r;
    drg+=da*G[k]*(-1.);
    drg.shift(2*r);
    drj+=da*J[k];
    drf+=Y[i]*B[k]*(2*r);
  }
  auto odd=[](auto w,double z){return w*(1.-z*.5)+w*w*w*(1./6.);};
  auto even=[](auto w,auto r,double z){
    auto out=w*w*(.5-z*.25)+w*w*w*w*(1./24.)+r;
    out.shift(1.-z*.5+z*z*.125);
    return out;
  };
  double z=a.z[t];
  auto ox=odd(u,z),oy=odd(v,z);
  auto ex=even(u,dxr,z),ey=even(v,dyr,z);
  auto ctr=ctrl0+(p[61]*(2./3)+X[61]*(.002*2.67010586735269/6))*lap;
  REP(l,53)ctr=ctr-ctrl1[l]*a.right[(l+a.basis)*65+t];
  auto wx=u*u*.5;wx.shift(1.-.5*z);
  auto c0=ox-odd(score[t+1],a.z[t+1])-ctr*wx*.00094;
  auto c1=ex-even(score[t+1],dxp,a.z[t+1])-ctr*ox*.00094;
  auto od=(u*u+u*v+v*v)*(1./6.);od.shift(1.-z*.5);
  auto ed=(u+v)*(.5-z*.25)+(u+v)*(u*u+v*v)*(1./24.);
  auto o2=(u+v*2.)*(1./3.);
  auto e2=(u*u+u*v*2.+v*v*3.)*(1./12.);e2.shift(1.-z*.5);
  auto fy=v*v*.5;fy.shift(1.-z*.5);
  auto zo=fy*df;auto ze=oy*df+drf;
  auto co=po*ey+pe*oy;auto ce=po*oy+pe*ey;
  auto fo=qo*ex+qe*ox;auto fe=qo*ox+qe*ex;
  auto q0=bg*od+grad*o2+b00*co+pbo*ey+pbe*oy-(po*ze+pe*zo);
  auto q1=bg*ed+grad*e2+drg+b00*ce+pbo*oy+pbe*ey-(po*zo+pe*ze);
  auto r0=jg*od+b01*co-bx*fo;
  auto r1=jg*ed+drj+b01*ce-bx*fe;
  if constexpr(d){
   const int Cnt=35;
   REP(j,Cnt){
    auto row=[&](int k,C c){values[k*Cnt+j]+=abs2(c)/64.;};
    C p0=j<=13?c0.c[j]:C{},p1=j<=16?c1.c[j]:C{};
    C e0=j<=29?q0.c[j]:C{},e1=j<=32?q1.c[j]:C{};
    C f0=j<=31?r0.c[j]:C{},f1=j<=34?r1.c[j]:C{};
    row(0,p0);row(1,p0+e0*.001);row(2,p0+(e0+f0)*.001);
    row(3,p1);row(4,p1+e1*.001);row(5,p1+(e1+f1)*.001);
   }
  }else{
   values[t]=c0.c[0].r+gate*.001*(q0.c[0].r+active*r0.c[0].r);
   values[T+t]=c1.c[0].r+gate*.001*(q1.c[0].r+active*r1.c[0].r);
  }
 }
}
API void run(int n,int d,const int*K,const Pair*tab,const int*ll,int rows,int ntri,int basis,const View*tri,
 const double *coe,const double *right,const double *diag,const double *lap,const double *z,
 const double*radial,const C*x,const C*dx,const C*y,const C*dy,V*values,V*meta){
 Task t={K,tab,ll,rows,ntri,basis,tri,coe,right,diag,lap,z,radial};
 if(d){
  auto w=(Space<1>*)malloc(sizeof(Space<1>));
  REP(i,n)eval(t,x+i*M,dx+i*M,y+i*M,dy+i*M,values+i*210,meta+i*14,w);
  free(w);
 }else{
  auto w=(Space<0>*)malloc(sizeof(Space<0>));
  REP(i,n)eval(t,x+i*M,nullptr,y+i*M,nullptr,values+i*128,meta+i*7,w);
  free(w);
 }
}


