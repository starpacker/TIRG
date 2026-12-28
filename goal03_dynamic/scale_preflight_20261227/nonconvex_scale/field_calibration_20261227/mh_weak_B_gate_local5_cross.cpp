#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <unordered_map>
#include <vector>
using namespace std;using Key=uint64_t;using Int=int64_t;using I128=__int128_t;
constexpr int N=123; struct Mode{int x,y,z,K,Q;bool vis;};
vector<Mode> modes; struct Pair{int a,b,n;};
vector<Pair> pairs[N]; int index3[19][19][19];
int findmode(int x,int y,int z){if(abs(x)>9||abs(y)>9||abs(z)>9)return -1;return index3[x+9][y+9][z+9];}
Key pack(int *ids,int n){sort(ids,ids+n);Key k=0;for(int j=0;j<n;j++)k=(k<<9)|ids[j];return k;}
void unpack(Key key,int *t,int n){for(int j=n-1;j>=0;j--){t[j]=key&511;key>>=9;}}
int rev(int i){return i<123?122-i:123+122-(i-123);}
long double var(int i){return i<123?5.L/(5*modes[i].K+9):1.L/500;}
struct Moment {long double val=0,ab=0;};
unordered_map<Key,Int> raw;unordered_map<Key,Moment> wick3,wick1;
constexpr long double den=600.L*1000000000000.L;
void insert_raw(Key key,I128 n){auto &v=raw[key];I128 z=I128(v)+n;if(z>numeric_limits<Int>::max()||z<numeric_limits<Int>::min()){cerr<<"overflow";exit(2);}v=(Int)z;}
void wick_rec(int *t,int n,int idx,int used,int *left,int m,long double coef){
 if(idx==n){if(m==5)return;int a[5];copy(left,left+m,a);Key key=pack(a,m);auto &D=m==3?wick3:wick1;auto &v=D[key];v.val+=coef;v.ab+=abs(coef);return;}
 if(used&(1<<idx)){wick_rec(t,n,idx+1,used,left,m,coef);return;}
 left[m]=t[idx];wick_rec(t,n,idx+1,used,left,m+1,coef);
 for(int j=idx+1;j<n;j++)if(!(used&(1<<j))&&rev(t[idx])==t[j])wick_rec(t,n,idx+1,used|(1<<j),left,m,coef*var(t[idx]));
}
long double sums[6][6]{};long double upp[6][6]{};long long counts[6][6]{};
void add_moment(Key k,int degree,long double coef,long double ab){
 if(coef==0&&ab==0)return;int t[5];unpack(k,t,degree);
 int common=0;long double norm=1;int m=0,prev=-1;
 for(int i=0;i<degree;i++){int a=t[i];common+=(a<123&&modes[a].vis);m=(a==prev?m+1:1);norm*=var(a)*m;prev=a;}
 int other=degree-common;long double v=coef*coef*norm;
 sums[common][other]+=v;
 // long double for diagnostic only; conservative interval guard of roundoff
 // will follow separately if this comparison is viable.
 upp[common][other]+=pow(abs(coef)+1e-8L*ab,2)*norm*(1+1e-8L);
 counts[common][other]++;
}

struct Wterm {int d; array<int,3> t;long double c;};
struct Rterm{Key k;Int n;};
void contractions(){
 vector<Rterm> vec;vec.reserve(raw.size());
 vector<uint32_t> bymode[N];
 for(auto [k,n]:raw)if(n){
  uint32_t idx=vec.size();vec.push_back({k,n});
  int t[5];unpack(k,t,5);int prev=-1;
  for(int j=0;j<5;j++)if(t[j]<N&&modes[t[j]].vis&&t[j]!=prev){bymode[t[j]].push_back(idx);prev=t[j];}
 }
 // group by independent noise1 Wick monomial; no inner product across groups.
 ifstream in("MH_LOCAL5_W.txt");int n;in>>n;
 map<array<int,3>,vector<Wterm>> groups;
 for(int i=0;i<n;i++){array<int,3> key;Wterm w;in>>key[0]>>key[1]>>key[2]>>w.d>>w.t[0]>>w.t[1]>>w.t[2]>>w.c;groups[key].push_back(w);}
 long double sums[4]{},upper[4]{};long long calls[4]{},distinct[4]{},maxgroup=0;
 for(auto &[g,ws]:groups){
  int ndeep=g[0],d=3-ndeep;assert(d==ws[0].d);
  vector<unordered_map<Key,Moment>> acc(d+1);
  for(auto &w:ws){
   for(int mask=1;mask<(1<<d);mask++){
    int sel[3],ns=0,remain[3],nr=0;
    long double wf=w.c;
    for(int a=0;a<d;a++)if(mask&(1<<a)){sel[ns++]=rev(w.t[a]);wf*=var(w.t[a]);}else remain[nr++]=w.t[a];
    // Use least common selected mode list to limit enumeration.
    sort(sel,sel+ns,[&](int a,int b){return bymode[a].size()<bymode[b].size();});
    for(uint32_t idx:bymode[sel[0]]){
     auto z=vec[idx];int t[5];unpack(z.k,t,5);int match[3],ways=1;bool ok=true;
     for(int j=0;j<ns;j++){
      auto lo=lower_bound(t,t+5,sel[j]);auto hi=upper_bound(t,t+5,sel[j]);
      if(lo==hi){ok=false;break;}match[j]=lo-t;ways*=hi-lo;
     }
     if(!ok)continue;
     int left[8],m=0;
     for(int j=0;j<nr;j++)left[m++]=remain[j];
     for(int j=0;j<5;j++)if(find(match,match+ns,j)==match+ns)left[m++]=t[j];
     long double val=wf*((long double)z.n/den)*ways;
     auto kk=pack(left,m);auto &u=acc[ns][kk];u.val+=val;u.ab+=abs(val);calls[ns]++;
    }
   }
  }
  // W noise-degree variance. Source/other remainder monomials are orthogonal.
  long double nv=pow(1.L/500,ndeep);if(ndeep==2&&g[1]==g[2])nv*=2;
  for(int r=1;r<=d;r++){
   int m=d+5-2*r;distinct[r]+=acc[r].size();maxgroup=max(maxgroup,(long long)acc[r].size());
   for(auto [k,v]:acc[r]){int t[8];unpack(k,t,m);long double norm=nv;int prev=-1,mult=0;
    for(int j=0;j<m;j++){mult=(t[j]==prev?mult+1:1);norm*=var(t[j])*mult;prev=t[j];}
    sums[r]+=v.val*v.val*norm;
    upper[r]+=pow(abs(v.val)+1e-8L*v.ab,2)*norm*(1+1e-8L);
   }
  }
 }
 cout<<setprecision(18)<<"{\n\"scope\":\"exact cross-contraction combinatorics; long double guarded diagnostics\",\"groups\":"<<groups.size()<<",\"max_group_coefficients\":"<<maxgroup<<",\"rows\":[";
 for(int j=1;j<=3;j++){if(j>1)cout<<",";cout<<"{\"r\":"<<j<<",\"degree\":"<<8-2*j<<",\"calls\":"<<calls[j]<<",\"coefficients\":"<<distinct[j]<<",\"variance\":"<<(double)sums[j]<<",\"guarded_display\":"<<(double)upper[j]<<"}";}
 cout<<"]}\n";
}

int main(){
 assert(numeric_limits<long double>::digits>=64);
 ifstream in("MH_LOCAL5_MODES.txt");int n;in>>n;assert(n==N);
 fill(&index3[0][0][0],&index3[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){Mode m;int v;in>>m.x>>m.y>>m.z>>m.K>>v;m.Q=m.K+1;m.vis=v;modes.push_back(m);index3[m.x+9][m.y+9][m.z+9]=i;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){auto a=modes[i],b=modes[j];int t=findmode(a.x+b.x,a.y+b.y,a.z+b.z);int z=-9*(a.x*b.x+a.y*b.y+a.z*b.z);if(t>=0&&z)pairs[t].push_back({i,j,z});}
 raw.reserve(5000000);long long calls=0;
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  auto A=modes[a],B=modes[b],C=modes[c];int k=findmode(-A.x-B.x-C.x,-A.y-B.y-C.y,-A.z-B.z-C.z);if(k<0||pairs[k].empty())continue;
  int mult=(a==c?1:((a==b||b==c)?3:6));int Qs=modes[k].Q+A.Q+B.Q+C.Q;
  int ids[3]={a,b,c};int qs[3]={A.Q,B.Q,C.Q};
  for(int mask=0;mask<8;mask++){
   int dx[3],yy[3],v[3];for(int j=0;j<3;j++){bool z=mask&(1<<j);dx[j]=z?1000:-qs[j];yy[j]=z?1000:1000-qs[j];v[j]=ids[j]+(z?123:0);}
   I128 dsum=0;for(int j=0;j<3;j++)if(!(mask&(1<<j)))dsum+=I128(dx[(j+1)%3])*dx[(j+2)%3];
   I128 num=I128(1000000)*dsum+I128(2000)*dx[0]*dx[1]*dx[2]-I128(Qs)*yy[0]*yy[1]*yy[2];
   if(!num)continue;
   for(auto p:pairs[k]){int t[5]={p.a,p.b,v[0],v[1],v[2]};insert_raw(pack(t,5),num*mult*p.n);calls++;}
  }
 }
 cerr<<"raw calls "<<calls<<" distinct "<<raw.size()<<endl;
 contractions();return 0;
 long long nonzero=0;for(auto [key,n]:raw){if(!n)continue;nonzero++;
  int t[5],l[5],r[5];unpack(key,t,5);for(int j=0;j<5;j++)r[j]=rev(t[j]);auto it=raw.find(pack(r,5));assert(it!=raw.end()&&it->second==n);long double c=(long double)n/den;
  add_moment(key,5,c,abs(c));wick_rec(t,5,0,0,l,0,c);
 }
 cerr<<"nonzero "<<nonzero<<" degree3 "<<wick3.size()<<" degree1 "<<wick1.size()<<endl;
 ofstream low("MH_WEAK_B_GATE_LOCAL5_LOW.txt");low<<setprecision(numeric_limits<long double>::max_digits10);
 for(auto [k,v]:wick3){add_moment(k,3,v.val,v.ab);low<<3<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}
 for(auto [k,v]:wick1){add_moment(k,1,v.val,v.ab);low<<1<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}
 cout<<setprecision(18)<<"{\n\"raw_calls\":"<<calls<<",\"raw_distinct\":"<<raw.size()<<",\"nonzero\":"<<nonzero<<",\"degree3\":"<<wick3.size()<<",\"degree1\":"<<wick1.size()<<",\"rows\":[";
 bool first=true;for(int i=0;i<=5;i++)for(int j=0;j<=5-i;j++)if(counts[i][j]){if(!first)cout<<",";first=false;cout<<"\n{\"common\":"<<i<<",\"other\":"<<j<<",\"count\":"<<counts[i][j]<<",\"variance\":"<<(double)sums[i][j]<<",\"guarded_display\":"<<(double)upp[i][j]<<"}";}
 cout<<"\n]}\n";
}
