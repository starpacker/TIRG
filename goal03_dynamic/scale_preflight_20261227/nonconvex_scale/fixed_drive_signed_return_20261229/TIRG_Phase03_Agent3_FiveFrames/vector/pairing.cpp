#define PRESSURE_CHECK
#include "check.cpp"
int main(){
 assert(fegetround()==FE_TONEAREST);
 setup();
 cout<<setprecision(15);
 Poly p,r,dr;
 auto lo=load<Packed>("lo");
 auto coef=load<array<double,3>>("coef");
 assert(lo.size()==11593&&coef.size()>=lo.size());
 for(auto x:load<Datum>("p"))p[x.w]=x.c;
 for(size_t i=0;i<lo.size();i++){
    auto k=lo[i].w;
    int a=degree(k);
    if(a==1 || a==3)r[k]=coef[i][0];
 }
 for(auto [k,c]:p)assert(r.count(k));
 vector<Term> pot;
 for(int i=1;i<=123;i++) {
   pot.push_back({2,{i,neg[i]},d/2});
   for(auto &w:W[neg[i]])if(w.m==3)
      pot.push_back({4,{i,w.x[0],w.x[1],w.x[2]},w.c/4});
 }
 for(auto [k,c]:r)for(auto &w:pot)mul(dr,Roots(k),w,c-p[k]);
 T b,c,t[8],err;
 for(auto [k,x]:r)b=b+x*x*norm2(pack(k));
 for(auto [k,x]:dr)if(degree(k)==7)err=err+norm2(pack(k))*x*x;
 for(auto [k,x]:load<Datum>("pW"))dr[k]=dr[k]+x;
 for(auto [k,x]:dr){
    T y=norm2(pack(k))*x;c=c+r[k]*y;t[degree(k)]=t[degree(k)]+y*x;
 }
 T v=t[1]+t[3]+t[5]+t[7];
 cout<<"r2 "<<b<<" r2W "<<c<<" r2W2 "<<v<<" dW7 "<<root(err)<<"\n";
 for(int j:{1,3,5,7})cout<<"level "<<j<<" "<<root(t[j])<<"\n";
 return 0;
}
