#include <cstdint>
#include <limits>
#include <cfenv>
#ifdef NDEBUG
#error Assertions required
#endif
#ifdef __FAST_MATH__
#error Do not enable fast-math
#endif
#include <iostream>
#include <iomanip>
#include <cmath>
#include <array>
#include <map>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cassert>
#include <string>
using namespace std;
struct T {
 double l,h;
 T(double l=0):l(l),h(l){}
 T(double l,double h):l(l),h(h){}
 double u()const{return max(fabs(l),fabs(h));}
};
inline double up(double a){return nextafter(a,INFINITY);}
inline double dn(double a){return nextafter(a,-INFINITY);}
T operator+(T a,T b){return {dn(a.l+b.l),up(a.h+b.h)};}
T operator-(T a,T b){return {dn(a.l-b.h),up(a.h-b.l)};}
T operator*(T a,T b){double h=a.l*b.l,j=a.h*b.h,k=a.l*b.h,l=a.h*b.l;return {dn(min(min(h,j),min(k,l))),up(max(max(h,j),max(k,l)))};}
T operator/(T a,T b){assert(b.l>0);return a*T(dn(1/b.h),up(1/b.l));}
T root(T a){return {dn(sqrt(max(a.l,0.0))),up(sqrt(max(a.h,0.0)))};}
ostream&operator<<(ostream&o,T a){return o<<"["<<a.l<<","<<a.h<<"]";}
using V=array<int,3>;
V operator+(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V operator-(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
int dot(V a,V b){return 9*(a[0]*b[0]+a[1]*b[1]+a[2]*b[2]);}
using Key=uint64_t;
using Poly=unordered_map<Key,T>;
struct Roots {int n=0; int x[9]; void add(int p){assert(n<9);x[n++]=p;}
Key code()const{int y[9]; copy(x,x+n,y);sort(y,y+n); Key k=0; for(int i=0;i<n;i++) k=k*128+y[i]; return k;}
Roots(){} Roots(Key k){while(k){add(k%128);k/=128;}}};
V v[124]; T s[124],m[124]; int neg[124],z;map<V,int> ids;
int lut[48][124];
int first[124]; vector<int> good[124];
int orbitSize(Key key){
 if(!key)return 1;
 Roots a(key); int p=a.x[a.n-1],cnt=0;
 for(int j=0;j<a.n;j++){
  int q=a.x[j];if(first[q]!=p)continue;
  bool used=false;for(int k=0;k<j;k++)if(a.x[k]==q)used=true;
  if(used)continue;
  for(int o:good[q]){
   Roots b; for(int i=0;i<a.n;i++)b.add(lut[o][a.x[i]]);
   if(b.code()==key)cnt++;
  }
 }
 assert(cnt&&48%cnt==0);return 48/cnt;
}
Key canonical(const Roots& a){
 if(!a.n)return 0;
 int p=999;
 for(int j=0;j<a.n;j++)p=min(p,first[a.x[j]]);
 Key best=~Key(0);
 for(int j=0;j<a.n;j++){
  int q=a.x[j];if(first[q]!=p)continue;
  bool used=false;for(int k=0;k<j;k++)if(a.x[k]==q)used=true;
  if(used)continue;
  for(int o:good[q]){
   Roots b;for(int k=0;k<a.n;k++)b.add(lut[o][a.x[k]]);
   best=min(best,b.code());
  }
 }
 return best;
}
 T d,eta=42;
struct Term{int m;int x[4];T c;};
vector<Term> W[124], B[124];
void setup(){
 int N=0;
 for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
 V p={i,j,k}; if(dot(p,p)>81)continue; v[++N]=p;ids[p]=N;}
 assert(N==123);z=ids[{0,0,0}]; T var,b0=T(0)-eta;
 for(int i=1;i<=123;i++){
 neg[i]=ids[V{}-v[i]];m[i]=T(dot(v[i],v[i]))+2.5;s[i]=T(1)/m[i];
 var=var+s[i];b0=b0+s[i]*(T(dot(v[i],v[i]))-eta*.5);}
 d=1-2.5+var*.5;
 T c=27./8+var*var/8-3*var/4, w2;
 map<V,T> cv;
 for(int i=1;i<=123;i++){
    w2=w2+d*d*s[i]*s[i]/2;
    for(int j=1;j<=123;j++)cv[v[i]+v[j]]=cv[v[i]+v[j]]+s[i]*s[j];
 }
 for(auto [k,x]:cv)w2=w2+x*x/24;
 T ex=1,term=1;
 for(int i=1;i<=40;i++){term=term*c/i;ex=ex+term;}
 T expcap=ex+2*term*c/41, chi2=(expcap*expcap-1-2*c)*w2/(c*c);
 assert(c.l>(T(226)/100).h && root(w2).h<(T(20)/100).l);
 assert(c.h<3 && expcap.h<(T(9665)/1000).l && chi2.h<(T(6181)/10000).l);
 cout<<"density cap "<<expcap.h<<", chi-square cap "<<chi2.h<<"\n";
 int o=0;V perm={0,1,2};do{for(int mask=0;mask<8;mask++){for(int i=1;i<=123;i++){
 V a;for(int j=0;j<3;j++)a[j]=v[i][perm[j]]*((mask>>j&1)?1:-1);lut[o][i]=ids[a];}o++;}}while(next_permutation(perm.begin(),perm.end()));
 assert(o==48);
 for(int i=1;i<=123;i++){
  first[i]=i;
  for(int j=0;j<48;j++)first[i]=min(first[i],lut[j][i]);
  for(int j=0;j<48;j++)if(first[i]==lut[j][i])good[i].push_back(j);
 }
 B[z].push_back({0,{0},b0});
 for(int p=1;p<=123;p++){
 W[p].push_back({1,{p},d});
 for(int i=1;i<=123;i++)for(int j=i;j<=123;j++){
   if(v[i]+v[j]==v[p]) B[p].push_back({2,{i,j},(T(-dot(v[i],v[j]))-eta*.5)*(i==j?1:2)});
   auto it=ids.find(v[p]-v[i]-v[j]); if(it==ids.end()||it->second<j)continue;
   int k=it->second;
   W[p].push_back({3,{i,j,k},T(1)/(i==k?6:(i==j||j==k?2:1))});
 }}
}
bool group_average=true;
void combine(Poly& out,const Roots& base, int used, const Term &e, int q,T c,Roots& y){
 if(q==e.m){int n=y.n; for(int j=0;j<base.n;j++) if(!(used>>j&1)) y.add(base.x[j]);
 Key k=group_average?canonical(y):y.code(); out[k]=out[k]+c; y.n=n; return;}
 int p=e.x[q];y.add(p);combine(out,base,used,e,q+1,c,y);y.n--;
 for(int j=0;j<base.n;j++)if(!(used>>j&1)&&base.x[j]==neg[p]) combine(out,base,used|(1<<j),e,q+1,c*s[p],y);
}
T sqnorm(const Poly& p,bool centered=true){T total;
 for(auto [key,c]:p){Key k=key;if(!k&&centered)continue;T q=c*c/orbitSize(k); int prev=-1,fac=1;while(k){int i=k%128;k/=128;if(i==prev)fac++;else fac=1;prev=i;q=q*(fac*s[i]);}
 total=total+q;}return total;}
void diag(const string& name,Poly& p){cout<<name<<" #"<<p.size()<<" mean "<<p[0]<<" sd "<<root(sqnorm(p))<<"\n";}

#include <fstream>
void mul(Poly&out,Roots a,const Term&t,T v){Roots y;combine(out,a,0,t,0,v*t.c,y);}
void save(const char* name,Poly& p,bool zero=false) {
 ofstream f(name,ios::binary);diag(name,p);
 for(auto [k,c]:p)if(k||zero){f.write((char*)&k,8);f.write((char*)&c,sizeof c);}
}
int main(){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(15)<<unitbuf;
 setup();
 Poly rhs,anchor,base;
 for(int l=1;l<=123;l++)if(first[l]==l){
   int n=count(first+1,first+124,l);
   for(auto &b:B[l]){
     Roots a;for(int j=0;j<b.m;j++)a.add(b.x[j]);
     for(auto &w:W[neg[l]])mul(rhs,a,w,b.c*n);
     a.add(neg[l]);Key k=canonical(a);rhs[k]=rhs[k]+b.c*n*m[l];
   }
 }
 int legs[]={ids[{1,0,0}],ids[{-1,-1,0}],ids[{-1,-1,0}],ids[{1,2,0}]};
 for(int i=0;i<4;i++){
   int p=legs[i];
   Roots a;for(int j=0;j<4;j++)if(j!=i)a.add(legs[j]);
   for(auto &b:B[p])mul(base,a,b,T(i==3?21:-19)/40);
 }
 for(int i=0;i<3;i++){
   int p=legs[i],l=legs[3];
   int r[2],k=0;for(int j=0;j<3;j++)if(j!=i)r[k++]=legs[j];
   for(int sw:{0,1}){
      if(sw)swap(p,l);
      for(auto &w:W[p]){
         for(int u=-1;u<w.m;u++)for(int v=-1;v<w.m;v++){
            if(u>=0&&(u==v||w.x[u]!=neg[r[0]]))continue;
            if(v>=0&&w.x[v]!=neg[r[1]])continue;
            Roots a;
            for(int j=0;j<w.m;j++)if(j!=u&&j!=v)a.add(w.x[j]);
            if(u<0)a.add(r[0]);
            if(v<0)a.add(r[1]);
            T fac=(u>=0?s[r[0]]:T(1))*(v>=0?s[r[1]]:T(1));
            for(auto &b:B[l])mul(anchor,a,b,fac*w.c*(sw?-1:1)/100);
         }
      }
   }
 }
 save("rhs",rhs);save("base",base);diag("adjustment",anchor);
 for(auto [k,x]:base)anchor[k]=anchor[k]+x;
 save("anchor",anchor);return 0;
}
