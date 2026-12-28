#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <vector>
using namespace std;using Key=uint64_t;
struct Term{int d;array<int,5> t;long double c,ab;};
struct Moment{long double c=0,ab=0;};
vector<Term> read(string name){ifstream f(name);int n;f>>n;vector<Term> p(n);for(auto &t:p){f>>t.d;for(int &k:t.t)f>>k;f>>t.c>>t.ab;}return p;}
Key pack(int *a,int n){assert(n<=8);sort(a,a+n);Key k=0;for(int j=0;j<n;j++){assert(a[j]<123&&a[j]>=0);k=(k<<7)|a[j];}return k;}
void unpack(Key k,int *t,int n){for(int j=n-1;j>=0;j--){t[j]=k&127;k>>=7;}assert(k==0);}
int rev(int i){return 122-i;}
vector<unordered_map<Key,Moment>> acc(9);long long calls[9]{};
void one(const Term &a,const Term &b,int mask){
 int sel[3],ns=0,left[8],nr=0;
 for(int i=0;i<a.d;i++)if(mask&(1<<i))sel[ns++]=rev(a.t[i]);else left[nr++]=a.t[i];
 int used=0,ways=1;
 for(int j=0;j<ns;j++){
  int n=0,p=-1;for(int k=0;k<b.d;k++)if(!(used&(1<<k))&&b.t[k]==sel[j]){n++;if(p<0)p=k;}
  if(!n)return;ways*=n;used|=1<<p;
 }
 for(int j=0;j<b.d;j++)if(!(used&(1<<j)))left[nr++]=b.t[j];
 auto &z=acc[nr][pack(left,nr)];z.c+=a.c*b.c*ways;z.ab+=a.ab*b.ab*ways;calls[nr]++;
}
int main(){
 assert(numeric_limits<long double>::digits>=64);
 auto H=read("MH_PREP_SIGNED_H_STEIN_EXACT.txt"),F=read("MH_PREP_SIGNED_F_EXACT.txt");vector<uint32_t> idx[123];vector<uint32_t> shortF;
 for(uint32_t j=0;j<F.size();j++){auto &b=F[j];if(b.d<5){shortF.push_back(j);continue;}int prev=-1;for(int k=0;k<b.d;k++)if(b.t[k]!=prev){idx[b.t[k]].push_back(j);prev=b.t[k];}}
 for(auto &h:H){
  for(uint32_t j:shortF)for(int mask=0;mask<(1<<h.d);mask++)if(__builtin_popcount((unsigned)mask)<=F[j].d)one(h,F[j],mask);
  if(h.d==1){for(uint32_t j=0;j<F.size();j++)if(F[j].d==5)for(int mask=0;mask<2;mask++)one(h,F[j],mask);}
  else for(int mask=1;mask<8;mask++){
   int p=-1;for(int k=0;k<3;k++)if(mask&(1<<k)){int q=rev(h.t[k]);if(p<0||idx[q].size()<idx[p].size())p=q;}
   for(auto j:idx[p])one(h,F[j],mask);
  }
 }
 auto offsets=read("MH_PREP_SIGNED_F_STEIN_OFFSET_EXACT.txt");for(auto &a:offsets){int t[5];copy(a.t.begin(),a.t.begin()+a.d,t);auto &z=acc[a.d][pack(t,a.d)];z.c+=a.c;z.ab+=a.ab;calls[a.d]++;}
 cout<<setprecision(18)<<"{\"scope\":\"frozen trial product in nu1.8; true zero mode Stein control polynomial except H3 x F5 no-cross; guarded diagnostic\",\"rows\":[";
 bool first=true;for(int d=0;d<=8;d++)if(calls[d]){long double v=0,u=0,mc=0,ma=0;
  for(auto [k,z]:acc[d]){int t[8];unpack(k,t,d);long double norm=1;int prev=-1,m=0;for(int j=0;j<d;j++){m=(t[j]==prev?m+1:1);norm*=m;prev=t[j];}
   v+=z.c*z.c*norm;long double b=abs(z.c)+1e-6L*z.ab;u+=b*b*norm*(1+1e-6L);if(d==0){mc=z.c;ma=z.ab;}}
  if(!first)cout<<",";first=false;cout<<"{\"degree\":"<<d<<",\"calls\":"<<calls[d]<<",\"count\":"<<acc[d].size()<<",\"variance\":"<<(double)v<<",\"upper\":"<<(double)u<<",\"mean\":"<<(double)mc<<",\"mean_ab\":"<<(double)ma<<"}";}
 cout<<"]}\n";
}
