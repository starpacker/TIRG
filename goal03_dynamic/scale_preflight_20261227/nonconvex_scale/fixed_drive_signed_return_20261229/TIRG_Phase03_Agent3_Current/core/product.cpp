#define main unused_main
#include "source.cpp"
#undef main
int main(){
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(15)<<unitbuf;
 setup();
 Poly p,u;
 for(int i=1;i<=123;i++)for(auto &b:B[i]){
   Roots a;T e=m[i];
   for(int j=0;j<b.m;j++){a.add(b.x[j]);e=e+m[b.x[j]];}
   a.add(neg[i]);Key k=canonical(a);
   p[k]=p[k]+b.c*m[i]/e;
 }
 // Enclose the exact archived shift by neighboring decimal rationals.
 p[z]=p[z]-T(376426,376427)/1000000;
 save("p",p);
 vector<Term> pot;
 for(int i=1;i<=123;i++) {
   pot.push_back({2,{i,neg[i]},d/2});
   for(auto &w:W[neg[i]])if(w.m==3)
      pot.push_back({4,{i,w.x[0],w.x[1],w.x[2]},w.c/4});
 }
 u.reserve(1000000);
 for(auto [k,x]:p){
   Roots r(k);
   for(auto &w:pot)mul(u,r,w,x);
 }
 save("pW",u);
 assert(root(sqnorm(u)).h<(T(6577)/1000).l && root(sqnorm(p)).h<(T(871)/100).l);
}
