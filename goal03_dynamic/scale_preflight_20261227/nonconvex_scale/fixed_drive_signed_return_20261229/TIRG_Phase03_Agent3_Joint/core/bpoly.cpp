#define main auxiliary
#include "source.cpp"
#undef main
using U=uint64_t;
struct Packed{U w;int mass,lam;double norm;};
template<class T1>vector<T1> load(string name){
 ifstream f(name,ios::binary|ios::ate);assert(f);
 size_t n=f.tellg();assert(n%sizeof(T1)==0);
 vector<T1> out(n/sizeof(T1));f.seekg(0);
 f.read((char*)out.data(),n);assert(f);
 return out;
}
T norm2(Packed r){
 T n=T(r.mass)/48;U key=r.w;
 while(key){n=n*s[key%128];key/=128;}
 return n;
}
int degree(U w){int i=0;while(w){i++;w/=128;}return i;}
struct Datum{U w;T c;};
Packed pack(U key) {
  int prev=-1,count=0,fac=48/orbitSize(key),l=0;
  for(auto w=key;w;w/=128){
    int i=w%128;
    count=i==prev?count+1:1;fac*=count;prev=i;
    l+=500*dot(v[i],v[i])+1250;
  }
  return {key,fac,l,0.};
}
int main(){
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(14)<<unitbuf;
 setup();
 Poly p,b;
 for(auto x:load<Datum>("p"))p[x.w]=x.c;
 for(auto [x,c]:p)for(auto [y,h]:p)for(int j=0;j<48;j++){
    Roots w(y);Term t{w.n,{0},h/96};
    for(int a=0;a<w.n;a++)t.x[a]=lut[j][w.x[a]];
    mul(b,Roots(x),t,c);
 }
 diag("p^2/2",b);
 T p2[7];for(auto [k,x]:b)p2[degree(k)]=p2[degree(k)]+norm2(pack(k))*x*x;
 cout<<"p^2 rank 2 "<<2*root(p2[2])<<"\n";
 assert(2*b.at(0).h<76&&2*root(p2[2]).h<125&&2*root(p2[4]).h<177&&2*root(p2[6]).h<172);

 Poly h;
 T d23[6],d2[6];
 for(auto x:load<Datum>("p"))d2[degree(x.w)]=d2[degree(x.w)]+norm2(pack(x.w))*x.c*x.c;
 auto lo=load<Packed>("lo");
 auto a=load<array<double,3>>("jointcoef");
 assert(lo.size()==11593&&a.size()>=lo.size());
 for(size_t i=0;i<lo.size();i++){
    auto l=lo[i];int j=degree(l.w);T y=a[i][0]-(p.count(l.w)?p.at(l.w):T(0));
    assert(j<6 && (j%2 || !a[i][0]));
    if(j%2)for(auto &t:B[z])mul(h,Roots(l.w),t,y);
    d23[j]=d23[j]+norm2(l)*y*y;
 }
 for(int i:{1,3,5})cout<<"rank "<<i<<" p "<<root(d2[i])<<" diff "<<root(d23[i])<<"\n";
 assert(root(d23[1]).h<(T(11)/1000).l && root(d23[3]).h<(T(289)/1000).l && root(d23[5]).h<(T(53)/1000).l);
 // Dp=V+delta_gamma M - alpha e0
 T alpha=T(376426,376427)/1000000;
 auto c=[](int i,int j){return 2*(m[j]-m[i])/(m[i]+m[j]+m[ids.at(V{}-v[i]-v[j])]);};
 T val;
 for(int k=1;k<=123;k++){
    T t;
    for(int i=1;i<=123;i++) {
       auto g=ids.find(v[k]-v[i]);if(g==ids.end())continue;
       int j=g->second;
       T l=i==z?B[z][0].c-alpha:T(0);
       T u=(T(-dot(v[k],v[neg[j]]))-21)*2
            +m[k]*c(k,neg[i])+m[j]*c(neg[j],neg[i]);
       t=t+c(i,neg[k])*(l+s[j]*u);
    }
    Roots w;w.add(k);w.add(neg[k]);Key key=canonical(w);
    b[key]=b[key]-t*.5;val=val+t*t*s[k]*s[k]/2;
 }
 cout<<"correction "<<root(val)<<"\n";
 diag("b",b);T l[7];
 for(auto [k,x]:b)l[degree(k)]=l[degree(k)]+norm2(pack(k))*x*x;
 for(int j:{2,4,6})cout<<"rank "<<j<<" contribution "<<root(l[j])<<"\n";

 assert(root(sqnorm(b)).h<(T(1272)/10).l);
 save("bpoly",b);
 Poly E;group_average=false;
 E[0]=alpha;
 for(int i=1;i<=123;i++){
    Roots r;r.add(neg[i]);
    for(auto &t:W[i])mul(E,r,t,c(i,z));
 }
 group_average=true;
 cout<<"E0 "<<E.size()<<" mean "<<E[0]<<"\n";
 for(auto [x,v0]:p)for(auto [y,y0]:E){
    Roots w(y);Term t{w.n,{0},y0};
    for(int a=0;a<w.n;a++)t.x[a]=w.x[a];
    mul(h,Roots(x),t,v0);
 }
 Poly tzero;
 for(int i=1;i<=123;i++){
   for(auto &a:B[i])if(a.m==2){
     int j=a.x[0],k=a.x[1];
     T dp=a.c+(m[j]*c(j,neg[i])+m[k]*c(k,neg[i]))/(j==k?2:1);
     Roots r;r.add(neg[i]);r.add(j);r.add(k);
     auto key=canonical(r);
     h[key]=h[key]-c(i,z)*dp;tzero[key]=tzero[key]+c(i,z)*dp;
   }
 }
 T res=root(sqnorm(h)),tz=root(sqnorm(tzero));
 cout<<"dV0+pE0-T30 "<<res<<" T30 "<<tz<<"\n";
 assert(res.h<(T(423)/10).l && tz.l>(T(1485)/100).h);
}
