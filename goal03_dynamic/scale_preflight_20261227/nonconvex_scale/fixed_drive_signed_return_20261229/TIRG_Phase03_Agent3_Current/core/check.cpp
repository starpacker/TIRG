#define main source_entrypoint
#include "source.cpp"
#undef main
#include <fstream>
using U=uint64_t;
struct Packed{U w;int mass,lam;double norm;};
struct Low{int row,col;int64_t val;int times,pad=0;};
struct High{int row,col,val;};
template<class T1>vector<T1> load(string name){
 ifstream f(name,ios::binary|ios::ate);assert(f);
 size_t n=f.tellg();assert(n%sizeof(T1)==0);
 vector<T1> out(n/sizeof(T1));f.seekg(0);
 f.read((char*)out.data(),n);assert(f);
 return out;
}
T interval(int64_t x,int k){double u=double(x);return T(dn(dn(u)-k),up(up(u)+k));}
T norm2(Packed r){
 T n=T(r.mass)/48;U key=r.w;
 while(key){n=n*s[key%128];key/=128;}
 return n;
}
int degree(U w){int i=0;while(w){i++;w/=128;}return i;}
struct Datum{U w;T c;};
struct Stats{
 T lo,hi,en,weighted,gradient;
 void add(Packed r,T c){
   T v=norm2(r)*c*c, a=T(r.lam)/500;
   if(degree(r.w)<=5)lo=lo+v;else hi=hi+v;
   en=en+v/a;weighted=weighted+v/(a*a);gradient=gradient+v*a;
 }
 void out(string name){
   cout<<name<<" low "<<root(lo)<<" high "<<root(hi)<<" total "<<root(lo+hi)<<" negative "<<root(en)<<" double "<<root(weighted)<<" derivative "<<root(gradient)<<"\n";
 }
};
struct Shift{U id;int64_t val;int col,times;};
struct Extra{U id;int col,val;};
Packed pack(U key) {
  int prev=-1,count=0,fac=48/orbitSize(key),l=0;
  for(auto w=key;w;w/=128){
    int i=w%128;
    count=i==prev?count+1:1;fac*=count;prev=i;
    l+=500*dot(v[i],v[i])+1250;
  }
  return {key,fac,l,0.};
}
#ifndef PRESSURE_CHECK
int main(int argc,char** argv){
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(13)<<unitbuf;
 setup();
 auto x=load<array<double,3>>("coef");
 auto lo=load<Packed>("lo"),hi=load<Packed>("hi");
 int n=lo.size(),mH=hi.size();
 auto ext=load<U>("extra");
 assert(n==11593&&x.size()==n+ext.size());
 for(size_t i=0;i<ext.size();i++)assert(x[n+i][0]==0);
 vector<array<T,3>> r(n+mH);
 unordered_map<U,int> ptr;
 for(int i=0;i<n;i++)ptr[lo[i].w]=i;
 for(int i=0;i<mH;i++)ptr[hi[i].w]=n+i;
 assert(int(ptr.size())==n+mH);
 for(auto a:load<Datum>("rhs"))r[ptr.at(a.w)][0]=a.c;
 for(auto a:load<Datum>("anchor"))r[ptr.at(a.w)][1]=a.c;
 ifstream extraSource("direct");
 if(extraSource.good())for(auto a:load<Datum>("direct"))r[ptr.at(a.w)][2]=a.c;
 for(U key:ext)assert(ptr.at(key)>=n);
 auto ky=[&](int j){return j<n?lo[j].w:ext.at(j-n);};

 for(int i=0;i<(int)x.size();i++)for(int k=0;k<3;k++){
   double v=x[i][k];assert(isfinite(v));
   if(!i||degree(ky(i))%2!=(k<2))assert(v==0);
 }
 auto apply=[&](int i,int j,T v){
   if(j<0)return;
   int di=degree(i<n?lo[i].w:hi[i-n].w),dj=degree(ky(j));
   if((di-dj)%2==0){
     if(di%2)for(int k=0;k<=1;k++)r[i][k]=r[i][k]+v*x[j][k];
     else r[i][2]=r[i][2]+v*x[j][2];
   }else if(!(di%2))r[i][2]=r[i][2]+v*x[j][1];
 };
 for(auto a:load<Low>("L"))apply(a.row,a.col,interval(a.val,a.times)/300000000000000.);
 ifstream stream("H",ios::binary);High a;while(stream.read((char*)&a,sizeof(a)))apply(n+a.row,a.col,T(a.val)/1500);
 assert(stream.eof()&&stream.gcount()==0);
 for(auto a:load<Shift>("EL")){
    auto it=ptr.find(a.id);
    if(it==ptr.end()){
       ptr[a.id]=n+mH;hi.push_back(pack(a.id));r.push_back({});mH++;
    }
    apply(ptr.at(a.id),n+a.col,interval(a.val,a.times)/300000000000000.);
 }
 cout<<"all orders through 7 "<<n+mH<<" center "<<r[0][2]<<"\n";
 Stats q[3],q0[3];
 T cross;
 for(auto a:load<Datum>("pW")){
    auto it=ptr.find(a.w);
    if(it!=ptr.end()){
       int i=it->second;
       cross=cross+r[i][1]*a.c*norm2(i<n?lo[i]:hi[i-n]);
    }
 }
 cout<<"pW cross "<<cross<<"\n";
 ptr.clear();
 for(int i=1;i<n+mH;i++){
   auto y=i<n?lo[i]:hi[i-n];
   for(int k=0;k<3;k++){
    if(degree(y.w)%2!=(k<2))continue;
    q[k].add(y,r[i][k]);if(i<n)q0[k].add(y,x[i][k]);
   }
 }
 for(size_t i=0;i<ext.size();i++)for(int k=1;k<=2;k++)if(x[n+i][k]!=0)q0[k].add(pack(ext[i]),x[n+i][k]);
 cout<<"through 7 "<<root(q[1].hi)<<" "<<root(q[2].hi)<<"\n";
 auto d=load<Extra>("EH");
 sort(d.begin(),d.end(),[](Extra a,Extra b){return a.id<b.id;});
 size_t ct=0;
 for(size_t i=0;i<d.size();){
    U key=d[i].id;int j=(degree(key)%2?1:2);T c;
    do{
      auto& a=d[i];
      int col=a.col+n;
      c=c+T(a.val)*(j==1?x[col][1]:(degree(ky(col))==7?x[col][1]:x[col][2]));
      i++;
    }while(i<d.size()&&d[i].id==key);
    q[j].add(pack(key),c/1500);ct++;
 }
 cout<<"rank 8 or 9 "<<ct<<"\n";
 for(int k=0;k<3;k++){q0[k].out("solution "+to_string(k));q[k].out("defect "+to_string(k));}
 cout<<"center "<<r[0][2]<<"\n";
 assert(argc==2);
 T R=root(q[1].lo+q[1].hi),S=root(q[2].lo+q[2].hi);
 T L1=root(q[1].lo),L2=root(q[2].lo);
 T eps=root(T(9526)/1000)*root(q[0].lo+q[0].hi);
 T err=(T(2256)/1000*root(T(9526)/1000)+T(192)/100*T(6577)/1000)*R
       +T(871)/100*L1+T(192)/100*cross.u()+T(20)/100*L2+T(235)/1000*S;
 T I=r[0][2]+T(-err.h,err.h);
 cout<<argv[1]<<" score error "<<eps.h<<" loss "<<err.h<<" interval "<<I
     <<" scaled "<<I*2*(T(3274977,3274978)/1000000000)<<"\n";
 assert(root(q[0].en).h<(T(28617)/1000000).l);
 assert(eps.h<(T(1284)/1000).l);
 assert(I.l>(T(13)/1000).h);
}
#endif
