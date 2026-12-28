#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <cfenv>
#include <cfloat>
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
unordered_map<Key,I128> raw;unordered_map<Key,Moment> wick3,wick1;
constexpr long double den=600.L*1000000000000.L*1000000000000.L;
long long b1factor=0;
void insert_raw(Key key,I128 n){auto &v=raw[key];assert(n<(I128(1)<<110)&&n>-(I128(1)<<110));I128 z=v+n;assert(z<(I128(1)<<120)&&z>-(I128(1)<<120));v=z;}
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
 int other=degree-common;assert(isfinite(coef)&&isfinite(ab)&&isfinite(norm)&&norm>1e-100L);long double v=coef*coef*norm;assert(v==0||v>1e-200L);
 sums[common][other]+=v;
 // long double for diagnostic only; conservative interval guard of roundoff
 // will follow separately if this comparison is viable.
 upp[common][other]+=((abs(coef)+1e-8L*ab)*(abs(coef)+1e-8L*ab))*norm*(1+1e-8L);
 counts[common][other]++;
}

struct Wterm {int d; array<int,3> t;long double c;};
struct Rterm{Key k;I128 n;};

Key packsrc(int *t,int n){assert(n<=8);sort(t,t+n);Key k=0;for(int j=0;j<n;j++){assert(t[j]<123&&t[j]>=0);k=(k<<7)|t[j];}return k;}
void unpacksrc(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&127;k>>=7;}assert(k==0);}
void contractions(){
 ifstream in("MH_LOCAL5_W.txt");int n;in>>n;
 map<array<int,3>,vector<Wterm>> groups;
 for(int i=0;i<n;i++){array<int,3> key;Wterm w;in>>key[0]>>key[1]>>key[2]>>w.d>>w.t[0]>>w.t[1]>>w.t[2]>>w.c;for(int k=1;k<=key[0];k++)key[k]=rev(key[k]);if(key[0]==2&&key[1]>key[2])swap(key[1],key[2]);groups[key].push_back(w);}
 vector<unordered_map<Key,Moment>> acc(9);long long calls=0,maxgroup=0;
 auto process=[&](int *p,int dp,long double pc,long double mass){
  array<int,3> key{0,0,0};int src[5],e=0;
  for(int i=0;i<dp;i++){if(p[i]<N)src[e++]=p[i];else{if(key[0]==2)return;key[++key[0]]=p[i]-N;}}
  auto it=groups.find(key);if(it==groups.end())return;
  long double nv=key[0]==0?1.L:key[0]==1?1.L/500:(1.L/500)*(1.L/500);if(key[0]==2&&key[1]==key[2])nv*=2;
  for(auto &w:it->second){
   for(int mask=0;mask<(1<<w.d);mask++){
    int sel[3],ns=0,remain[3],nr=0;long double wf=w.c*nv;
    for(int a=0;a<w.d;a++)if(mask&(1<<a)){sel[ns++]=rev(w.t[a]);wf*=var(w.t[a]);}else remain[nr++]=w.t[a];
    int used=0,ways=1;bool ok=true;
    for(int a=0;a<ns;a++){int pos=-1,mult=0;for(int b=0;b<e;b++)if(!(used&(1<<b))&&src[b]==sel[a]){if(pos<0)pos=b;mult++;}
      if(!mult){ok=false;break;}ways*=mult;used|=1<<pos;}
    if(!ok)continue;
    int t[8],m=0;for(int a=0;a<nr;a++)t[m++]=remain[a];for(int a=0;a<e;a++)if(!(used&(1<<a)))t[m++]=src[a];
    long double c=wf*pc*ways,ab=abs(wf)*mass*ways;
    auto &z=acc[m][packsrc(t,m)];z.val+=c;z.ab+=ab;calls++;
   }
  }
 };
 for(auto [k,n]:raw){if(!n)continue;int p[5];unpack(k,p,5);long double c=(long double)n/den;process(p,5,c,abs(c));}
 ifstream low("MH_QUINTIC_B1_PLOW.txt");int nn;low>>nn;
 for(int j=0;j<nn;j++){int d,p[3];long double c,a;low>>d>>p[0]>>p[1]>>p[2]>>c>>a;for(int k=0;k<d;k++)if(p[k]>=246)p[k]-=123;process(p,d,c,a);}
 assert(calls<1000000000);cout<<setprecision(18)<<"{\"scope\":\"conditional reference mean via exact same-noise Wick pairing, guarded source L2\",\"calls\":"<<calls<<",\"rows\":[";
 bool first=true;for(int m=0;m<=8;m++)if(!acc[m].empty()){
  long double v=0,u=0;for(auto [k,z]:acc[m]){int t[8];unpacksrc(k,t,m);long double norm=1;int prev=-1,mult=0;for(int i=0;i<m;i++){mult=t[i]==prev?mult+1:1;norm*=var(t[i])*mult;prev=t[i];}long double up=abs(z.val)+1e-6L*z.ab;v+=z.val*z.val*norm;u+=up*up*norm*(1+1e-6L);}
  if(!first)cout<<",";first=false;cout<<"{\"degree\":"<<m<<",\"count\":"<<acc[m].size()<<",\"variance\":"<<(double)v<<",\"upper\":"<<nextafter((double)u,numeric_limits<double>::infinity())<<"}";
 }
 cout<<"]}\n";
}

int main(){
 ifstream bf("MH_QUINTIC_B1_FACTOR.txt");bf>>b1factor;assert(b1factor>0);
 assert(numeric_limits<long double>::digits>=64 && numeric_limits<long double>::is_iec559 && fegetround()==FE_TONEAREST);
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
   I128 num=I128(1000000)*dsum+I128(2000)*dx[0]*dx[1]*dx[2]-I128(Qs)*yy[0]*yy[1]*yy[2];num=num*I128(1000000000000LL)-I128(b1factor)*yy[0]*yy[1]*yy[2];
   if(!num)continue;
   for(auto p:pairs[k]){int t[5]={p.a,p.b,v[0],v[1],v[2]};insert_raw(pack(t,5),num*mult*p.n);calls++;}
  }
 }
 cerr<<"raw calls "<<calls<<" distinct "<<raw.size()<<endl;
 contractions();return 0;
}
