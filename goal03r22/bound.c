/* Enclose the joint equal-time comparison by interval subdivision. */
#include <math.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
static inline double hi(double a,double b){return a>b?a:b;}
static inline double lo(double a,double b){return a<b?a:b;}
static inline double sq(double a){return a*a;}
static inline double pow8(double x){return sq(sq(sq(x)));}
typedef struct {double g,H,j3,j4,E,n,R,D,G,Z,X,t,M,T,L,a;int far,refine; double best,estimate,gs,extra;} data;
static inline double cm(double r){
 double m=lo(.469,11.1*r);
 m=lo(m,.35673*(1+2.026*r));
 m=lo(m,.26422*(1+7.026*r));
 m=lo(m,.19469*(1+17.026*r));
 m=lo(m,.13623*(1+37.026*r));
 m=lo(m,.07592*(1+97.026*r));
 #ifndef LEGACY
 m=lo(m,1.14341*(88.974*r-1));
 m=lo(m,.60772*(93.974*r-1));
 m=lo(m,.33648*(103.974*r-1));
 #endif
 return m;
}
static inline double diff(double A,double B,double m0,double m1,double c,double scale){
 double top=A+B*m1;
 double q=scale*cbrt(top*top);
 double den=c-q*B*B;
 double m=den<=0?m1:hi(m0,lo(m1,q*A*B/den));
 return q*sq(A+B*m)-c*m*m;
}
static inline double floorM(data *p,double r){
 double M=hi(p->M,p->T-.8*r),D=p->L-r;
 double loss=p->t*(.04058-(.04058*2.974-.04)*r);
 if(p->far)return lo(p->L,0)-r-.04058*6;
 double z=.02487*p->t*p->t;
 double y=hi(0,sqrt(hi(0,M-D))-sqrt(z));
 return D-loss+y*y;
}
/* Compare plus terms at upper endpoints and negative terms at lower
   endpoints. ray uses all powers normalized by d^8 on [b,infinity). */
static inline double box(data *p,double a,double b,double l,double r,int ray){
 double z=ray?1/b:1;
 if(ray){a=b=1;}
 double d=b*b, s=d*r, d0=a*a, s0=d0*l, v=sqrt(s);
 double e=1+3*s+6*s*s,e0=1+3*s0+6*s0*s0;
 if(ray){e=pow8(sqrt(z))+3*s*z*z+6*s*s;e0=6*s0*s0;}
 double h=.05*e0;
 double nb=.05*(e*p->E+(6+24*s)*s*p->n);
 double j=b*(p->g+b*(p->H+b*(p->j3+b*(p->j4+b*.0000273))));
 double c=.05*(e-(ray?0:1))*b*p->R;
 double main=ray?(nb*sq(sq(z))+j*z*z*z+c*z*z*z):nb+j+c;
 double D=p->far?lo(0,p->L)-r-.04058*6:p->L-r-p->t*(.04058-(.04058*2.974-.04)*l);
 double M=hi(D,floorM(p,r)-p->t*(.04058*2.974-.04)*(r-l));
 double M2=D-.066274*hi(0,1-2.974*l);
 double M1=p->far?lo(M,0):M;
 if(p->far) M2=lo(M2,0);
 double cost1=M1>=0?(ray?0:-h*d0*M1):-.05*e*d*M1*z*z;
 double cost2=M2>=0?(ray?0:-h*d0*M2):-.05*e*d*M2*z*z;
 double X=p->X*z+lo(.412*v,.101*b);
 double A=p->D*z*z*z+lo(p->G,p->extra+p->gs*sqrt(r))*b*z*z+.02*d*z;
 double B=p->Z*z/2+lo(v,.258*b)/6;
 double m0=s0,m1=cm(r)*d;
 if(p->far)h=.3*s0*s0;
 double pp=p->a*.00585856;
 double pay=diff(A,B,m0,m1,.005*h,pp)+cost1;
 pay=lo(pay,diff(A,B,m0,m1,.025*h,pp)+cost2);
 double f=p->a*pow8(X);
 return main+pay+f+1.e-9*((ray?0:1)+main+f+fabs(cost1)+fabs(cost2)+.025*h*m1*m1+pp*sq(A+B*m1)*(1+A+B*m1));
}
/* On a leaf, log-linear interpolation of all positive powers.
   Negative powers (negative coefficients) are discounted via Hoeffding. */
static inline double corrected(data *p,double a,double b,double l,double r){
 double td=sq((b-a)/a),tr=sq((r-l)/l);
 double delta8=hi(0,1-8*td-2*tr);
 double delta6=hi(0,1-4.5*td-.5*tr);
 double delta4=hi(0,1-2*td-.125*tr);
 double delta2=hi(0,1-.5*td);
 double D=p->far?lo(0,p->L)-r-.04058*6:p->L-r-p->t*(.04058-(.04058*2.974-.04)*l);
 double M=hi(D,floorM(p,r)-p->t*(.04058*2.974-.04)*(r-l));
 double M2=D-.066274*hi(0,1-2.974*l);
 if(p->far)M=lo(M,0);
 double upper[2]={0,0};
 for(int i=0;i<4;++i){
  double w=i&1?a:b, d=w*w, t=(i&2)?l:r, s=t*d;
  double e=1+3*s+6*s*s;
  double em=delta2+3*s*delta4+6*s*s*delta6;
  double h=.05*delta8*(p->far?6*s*s:e);
  double nb=.05*(e*p->E+(6+24*s)*s*p->n);
  double j=w*(p->g+w*(p->H+w*(p->j3+w*(p->j4+w*.0000273))));
  double c=.05*(e-1)*w*p->R;
  double X=p->X+lo(.412*sqrt(r),.101)*w;
  double A=p->D+lo(p->G,p->extra+p->gs*sqrt(r))*w+.02*d;
  double B=p->Z/2+lo(sqrt(t),.258)*w/6;
  /* min(sqrt(t),.258) may cross on the interval: use one branch throughout */
  if(l<.258*.258 && r>.258*.258)B=p->Z/2+sqrt(t)*w/6;
  double main=nb+j+c+p->a*pow8(X);
  double m1=cm(r)*d;
  for(int k=0;k<2;++k){
   double f=k?M2:M;
   double cost=-.05*(f>=0?em:e)*d*f;
   double pay=diff(A,B,l*d,m1,(k?.025:.005)*h,p->a*.00585856);
   double v=main+pay+cost+1.e-9*(1+main+fabs(cost)+.025*h*m1*m1+.006*sq(A+B*m1)*(1+A+B*m1));
   upper[k]=hi(upper[k],v);
  }
 }
 return lo(upper[0],upper[1]);
}
static void rec(data *p,double a,double b,double l,double r,int it){
 double val=box(p,a,b,l,r,0);
 if(val<=p->best)return;
 if(it<=0){if(a>0)val=lo(val,corrected(p,a,b,l,r));p->best=hi(p->best,val);return;}
 if((b-a)*r>.56*b*(r-l)){
  double d=(a+b)/2;
  rec(p,a,d,l,r,it-1);rec(p,d,b,l,r,it-1);
 }else{
  double m=(l+r)/2;
  rec(p,a,b,l,m,it-1);rec(p,a,b,m,r,it-1);
 }
}
static double one(const double *u,double alpha,int far,int depth,double cutoff){
 data p={u[0],u[1],u[2],u[3],u[4],u[5],u[6],u[7],u[8],u[9],u[10],u[11],u[12],u[13],u[14],alpha,far,depth,0,0,u[15],u[16]};
 double r[]={1./84,.022,.04,.071,.125,.21,.337};
 double a=0;
 for(double b=far?10.:.08;b<1.e6;b*=1.8){
  int done=1;
  for(int j=0;j<6;++j){
   double l=r[j],h=r[j+1];
   rec(&p,a,b,l,h,depth);
   if(p.best>=cutoff)return cutoff;
   if(b<6.)done=0;
   else if(done)for(int k=0;k<5;k++){
    if(box(&p,0,b,l+(h-l)*k/5,l+(h-l)*(k+1)/5,1)>0){done=0;break;}
   }
  }
  if(done)return p.best;
  a=b;
 }
 return cutoff;
}
API void solve(double *u,int count,double alpha,int far,int depth,double cutoff,double *out){
 for(int i=0;i<count;i++)out[i]=one(u+i*17,alpha,far,depth,cutoff);
}
