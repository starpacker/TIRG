#define main interval_program_main
#include "canonical_backward_interval_compact.cpp"
#undef main
int main(){
 assert(fegetround()==FE_TONEAREST);
 volatile double m=numeric_limits<double>::denorm_min(),two=2.;
 assert(m>0 && m*two>m);
 assert(down(1.)<1. && up(1.)>1.);
 assert(down(-1.)<-1. && up(-1.)>-1.);
 assert(down(0.)<0. && up(0.)>0.);
 assert(up(down(1.))==1. && down(up(-1.))==-1.);
 // check dense signed dyadic interval combinations against long double exact arithmetic
 uint64_t seed=192719;int n=0;
 auto rnd=[&](){seed=seed*6364136223846793005ULL+1;return ((int)(seed>>32)%4096)/4096.;};
 for(int z=0;z<20000;z++){
   double x=rnd(),y=rnd(),u=rnd(),v=rnd();I a(min(x,y),max(x,y)),b(min(u,v),max(u,v));
   I s=a+b,p=a*b,q=a/7;
   for(double t:{a.l,a.h})for(double w:{b.l,b.h}){
     long double cs=(long double)t+w,cp=(long double)t*w,cq=(long double)t/7;
     assert(s.l<=cs&&cs<=s.h&&p.l<=cp&&cp<=p.h&&q.l<=cq&&cq<=q.h);n++;
   }
 }
 cout<<"{\"scope\":\"IEEE754 nearest and directed neighbors; rational dyadic arithmetic corner audit\",\"checks\":"<<n<<",\"pass\":true}"<<endl;
}
