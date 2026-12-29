#define main legacy
#include "source.cpp"
#undef main
int main(){
   assert(fegetround()==FE_TONEAREST);setup();
   for(int k=0;k<2;k++){
   if(k)for(int i=1;i<=123;i++)for(auto &t:B[i]){
       if(!t.m){t.c=0;continue;}
       int u=t.x[0],v=t.x[1];
       t.c=(2*m[u]*(m[u]-m[i])+2*m[v]*(m[v]-m[i]))/(m[u]+m[v]+m[i])/(u==v?2:1);
   }
   Poly sq;
   for(int i=1;i<=123;i++)if(first[i]==i){
      int n=count(first+1,first+124,i);
      for(auto p:B[i]){
         Roots a;
         for(int j=0;j<p.m;j++)a.add(p.x[j]);
         for(auto t:B[neg[i]])mul(sq,a,t,n*p.c);
      }
   }
   cout<<setprecision(14);
   diag(k?"Hodge":"V2",sq);
   T sd2=sqnorm(sq),a=sq[0],err=root(T(9441)/100000*sd2);
   T upper2=root(a+err),upper4=root(root(a*a+2*a*err+T(9526)/1000*sd2));
   cout<<"L2 "<<upper2<<" L4 "<<upper4<<"\n";
   if(!k)assert(upper2.h<89 && upper4.h<122);
   else assert(upper2.h<55 && upper4.h<66);
   }
}
