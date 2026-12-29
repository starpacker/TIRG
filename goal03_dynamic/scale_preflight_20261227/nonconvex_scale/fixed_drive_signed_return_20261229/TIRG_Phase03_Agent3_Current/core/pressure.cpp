#define PRESSURE_CHECK
#include "check.cpp"
#undef main
int main(){
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(13)<<unitbuf;
 setup();
 auto trial=load<double>("phi");
 auto ext=load<U>("extra");
 assert(trial.size()==ext.size()&&trial.size()==2304);
 Stats test,rem;
 for(size_t i=0;i<ext.size();i++){
   assert(isfinite(trial[i]));
   test.add(pack(ext[i]),trial[i]);
 }
 Poly residual;
 for(auto a:load<Datum>("divergence"))residual[a.w]=a.c;
 for(auto a:load<Shift>("EL")){
    T y=interval(a.val,a.times)/300000000000000.;
    residual[a.id]=residual[a.id]+y*trial.at(a.col);
 }
 for(auto [key,c]:residual)if(key)rem.add(pack(key),c);
 cout<<"ranks up to 6 incl mean "<<residual[0]<<" count "<<residual.size()<<"\n";
 test.out("phi");rem.out("residual through rank 6");
 auto e=load<Extra>("EH");
 sort(e.begin(),e.end(),[](Extra a,Extra b){return a.id<b.id;});
 size_t ct=0;
 for(size_t i=0;i<e.size();){
   U key=e[i].id;assert(degree(key)==8);T c;
   do{c=c+T(e[i].val)*trial.at(e[i].col);i++;}while(i<e.size()&&key==e[i].id);
   rem.add(pack(key),c/1500);ct++;
 }
 cout<<"rank 8 "<<ct<<"\n";rem.out("residual all");
 T err=root(rem.lo+rem.hi);
 assert(err.h<(T(28363)/1000000000).l);
 return 0;
}
