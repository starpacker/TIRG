#define main legacy
#include "source.cpp"
#undef main

using D=std::array<int,5>;
struct Term5{
 D x{};int n=0;
 Term5(Key k,int sign){
    while(k){assert(n<5);int a=k%128;k/=128;x[n++]=sign?neg[a]:a;}
 }
};
using Tab=std::unordered_map<Key,T>;
T wt(Key k){
 T w=1;int prev=-1,r=0;
 while(k){int j=k%128;k/=128;
   r=j==prev?r+1:1;prev=j;w=w*r*s[j];}
 return w;
}
// Orders up to ten, drop highest digit at n=10 and use the top bit.
Key key(int *p,int n){
 sort(p,p+n);
 Key k=0;for(int i=0;i<min(n,9);i++)k=128*k+p[i];
 if(n==10)k|=1ULL<<63;
 return k;
}
T weight(Key k){
 if(!(k>>63))return wt(k);
 k-=1ULL<<63;
 int i=k%128,n=1;
 V rem{};
 for(Key q=k;q;q/=128){int j=q%128; rem=rem-v[j]; if(j==i)n++;}
 int j=ids.at(rem);assert(j>=i);return wt(k)*s[j]*(i==j?n:1);
}
void expand(Tab& p,const Term5& x,const Term5& y,T z,int b,int used,int *a,int n){
 if(b==y.n){
   int w[10];
   for(int i=0;i<n;i++)w[i]=a[i];
   for(int i=0;i<x.n;i++)if(!(used&(1<<i)))w[n++]=x.x[i];
   Key k=key(w,n);
   auto& t=p[k];t=t+z; return;
 }
 int k=y.x[b];a[n]=k;
 expand(p,x,y,z,b+1,used,a,n+1);
 for(int i=0;i<x.n;i++)if(!(used&(1<<i))&&x.x[i]==neg[k])
  expand(p,x,y,z*s[k],b+1,used|(1<<i),a,n);
}
T rate(Key k){
 T w;
 while(k){w=w+m[k%128];k/=128;}
 return w;
}
void run(vector<int> a,int mode, T u){

 Tab p;
 for(int j=0;j<(int)a.size();j++){
   Roots f;
   for(int i=0;i<(int)a.size();i++)if(i!=j)f.add(a[i]);
   for(auto &e:(mode?B:W)[a[j]])mul(p,f,e,mode?1:-1);
 }
 for(auto &[k,c]:p)c=c*(u-rate(k));
 Tab m4;
 int temp[10];
 for(auto [k,c]:p){
  Term5 a(k,0);
  for(auto [l,d]:p){
   Term5 b(l,1);
   expand(m4,a,b,c*d,0,0,temp,0);
  }
 }
 T v;
 for(auto [k,c]:m4)v=v+c*c*weight(k);
 int i=a.size()==3;
 double s2[2][2]={{25.1,6.52},{755,246}};
 double s4[2][2]={{33.5,16.21},{939,506}};
 assert(root(m4[0]).h<dn(s2[mode][i]));
 assert(root(root(v)).h<dn(s4[mode][i]));
 cout<<a.size()<<" "<<mode<<" "<<u<<" "<<p.size()<<" "<<m4.size()<<" "<<root(m4[0])<<" "<<root(root(v))<<"\n";
}
int main(){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST);setup();group_average=false;
 cout<<setprecision(15)<<unitbuf;
 for(int mode:{0,1}){
  run({ids[{1,2,0}]},mode,-50);
  run({ids[{1,0,0}],ids[{-1,-1,0}],ids[{-1,-1,0}]},mode,-50);
 }
}
