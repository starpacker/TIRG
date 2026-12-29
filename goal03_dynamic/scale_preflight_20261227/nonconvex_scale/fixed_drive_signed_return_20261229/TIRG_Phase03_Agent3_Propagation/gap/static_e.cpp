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
struct Term{int m;int x[3];T c;};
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
T score_bound(){
 T g[124],den[124],PU[124],PL[124],gap[124],Z(0);
 for(int k=1;k<=123;k++){
  V a=v[k];int l=0,M=0;
  for(int j=0;j<3;j++){l+=abs(a[j]);M=max(M,abs(a[j]));}
  gap[k]=9*l+2*max(1,(M+1)/2);
  den[k]=dot(a,a)+1;g[k]=1/den[k];Z=Z+g[k];
 }
 T Zmin=T(3340)/1000,Zmax=T(3396)/1000,total,checklo,checkhi;
 for(int k=1;k<=123;k++){
   T del;
   for(int j=1;j<=123;j++){
    V a=v[k]-v[j]; int l=0,M=0;for(int p=0;p<3;p++){l+=abs(a[p]);M=max(M,abs(a[p]));}
    T G=9*l+2*max(1,(M+1)/2);
    T sum;for(int i=1;i<=123;i++){auto it=ids.find(a-v[i]);if(it!=ids.end())sum=sum+g[i]*g[it->second];}
    del=del+sum*.5/(den[j]+G);
   }
   checklo=checklo+1/(den[k]+.5*Zmin);checkhi=checkhi+1/(den[k]+.5*Zmax-del);
   PL[k]=1/(den[k]+.5*Zmax);PU[k]=1/(den[k]+.5*Zmin-del);
 }
 assert(checklo.l>Zmin.h && checkhi.h<Zmax.l);
 T ev0=T(0)-eta;
 for(int i=1;i<=123;i++){
   ev0=ev0+(T(dot(v[i],v[i]))-eta*.5)*T(PL[i].l,PU[i].h);
   for(int j=1;j<=123;j++){
    auto it=ids.find(v[i]+v[j]);if(it==ids.end())continue;
    int k=it->second;
    T c=T(-dot(v[i],v[j]))-eta*.5;
    total=total+2*c*c*PU[i]*g[j]/(den[k]+gap[k]);
   }
 }
 total=total+ev0*ev0;
 cout<<"zero source "<<ev0<<" true score cap "<<root(total).h<<"\n";
 assert(root(total).h<(T(17614)/1000).l);
 return T(0,root(total).h);

}
void combine(Poly& out,const Roots& base, int used, const Term &e, int q,T c,Roots& y){
 if(q==e.m){int n=y.n; for(int j=0;j<base.n;j++) if(!(used>>j&1)) y.add(base.x[j]);
 Key k=canonical(y); out[k]=out[k]+c; y.n=n; return;}
 int p=e.x[q];y.add(p);combine(out,base,used,e,q+1,c,y);y.n--;
 for(int j=0;j<base.n;j++)if(!(used>>j&1)&&base.x[j]==neg[p]) combine(out,base,used|(1<<j),e,q+1,c*s[p],y);
}
Poly D(const Poly& f,vector<Term>* phi){
 Poly out;
 for(auto [k,c]:f){if(!k)continue;Roots y(k);T den;
 for(int j=0;j<y.n;j++)den=den+m[y.x[j]];c=c/den;
 for(int j=0;j<y.n;j++){int p=y.x[j]; Roots w;
 for(auto &e:phi[p])combine(out,y,1<<j,e,0,c*e.c,w);}
 }
 return out;
}
T sqnorm(const Poly& p,bool centered=true){T total;
 for(auto [key,c]:p){Key k=key;if(!k&&centered)continue;T q=c*c/orbitSize(k); int prev=-1,fac=1;while(k){int i=k%128;k/=128;if(i==prev)fac++;else fac=1;prev=i;q=q*(fac*s[i]);}
 total=total+q;}return total;}
void diag(const string& name,Poly& p){cout<<name<<" #"<<p.size()<<" mean "<<p[0]<<" sd "<<root(sqnorm(p))<<"\n";}
Poly avg(V I,V J,V K){Poly p;for(int o=0;o<48;o++){
 Roots x;for(auto u:{I,J,K})x.add(lut[o][ids.at(u)]); Key k=canonical(x);p[k]=p[k]+T(1)/48;}return p;}
void extend(Poly& a, const Poly& b, T c=1){for(auto [k,w]:b)a[k]=a[k]+w*c;}
double price(Key k,T x) {
 double a=x.u()/sqrt(double(orbitSize(k)));int prev=-1,r=0;
 while(k){int i=k%128;k/=128;if(i==prev)r++;else r=1;prev=i;a*=sqrt(r*s[i].u());}return a;
}
Poly pick(const Poly& p,int N){
 vector<pair<double,Key>> v;
 for(auto [k,x]:p)if(k)v.emplace_back(price(k,x),k);
 sort(v.rbegin(),v.rend());Poly out;
 for(int j=0;j<min(int(v.size()),N);j++){
 auto [a,k]=v[j];out[k]=p.at(k);
 }
 return out;
}
void run(bool joint_arm){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST);

 Poly A=avg({1,0,0},{0,1,0},{-1,-1,0}), Q=avg({1,1,0},{1,1,0},{-2,-2,0});
 Poly joint;extend(joint,A,54);if(joint_arm)extend(joint,Q,36);
 T cap=score_bound();int n=650;
 auto p=joint;

 auto r=D(p,W);diag("R1",r);
 auto S=pick(r,n);S[Key(z)*128*128+z*128+z]=0;
 Poly test=p;extend(test,S,-1);
 for(int i=0;i<2;i++){
  auto res=D(test,W);extend(res,test);extend(res,p,-1);
  for(auto [k,c]:S) if(k)test[k]=test[k]-(T(72)/100)*res[k];
 }
 auto res=D(test,W);extend(res,test);extend(res,p,-1);
 auto v0=D(test,B);diag("V",v0);diag("R",res);
 auto t=pick(v0,160);
 for(int i=0;i<3;i++){
   auto E=v0;extend(E,t,-1);extend(E,D(t,W),-1);
   T center=E[0],feev=root(T(9441)/100000*sqnorm(E)),feer=T(423)/10*root(sqnorm(res));
   T err=feev+feer,fin=center+T(-1,1)*err;
   cout<<"center "<<center<<" bias "<<feev<<" s charge "<<feer<<" final "<<fin<<"\n";
   if(i==2){
      T f2=4*fin;
      if(joint_arm)assert(f2.l>(T(-2837)/1000).h && f2.h<(T(-1999)/1000).l);
      else assert(f2.l>(T(-2631)/1000).h && f2.h<(T(-1867)/1000).l);
      cout<<(joint_arm?"f2 ":"only A e ")<<f2<<"\n";
   }
   for(auto [k,c]:t) if(k)t[k]=t[k]+(T(72)/100)*E[k];
 }
}
int main(){cout<<setprecision(12)<<unitbuf;setup();run(false);run(true);}
