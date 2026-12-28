#include <bits/stdc++.h>
#include <cfenv>
using namespace std;using Key=uint64_t;using I=__int128_t;constexpr int N=123,R=246;struct Mode{int x,y,z,K,Q;};vector<Mode>M;map<array<int,3>,int>idx;
int rev(int i){return i/N*N+N-1-i%N;}long double var(int i){return i<N?5.L/(5*M[i%N].K+12):1.L/500;}
struct Val{long double v=0,a=0;};map<pair<int,int>,Val> low[2];
long double normsum[2][4][4]{};long long counts[2][4][4]{};map<array<int,3>,long double> blockU[4][4][4],blockV[4][4][4][4];int fac(int n){int u=1;for(int i=2;i<=n;i++)u*=i;return u;}int comb(int n,int k){return fac(n)/fac(k)/fac(n-k);}
void norm(int z,int*t,int n,int k,long double c,long double a){
 int e=0,m=0,prev=-1,mult=0;long double v=1;
 for(int i=0;i<n;i++){e+=t[i]<N;m+=t[i]>=N;mult=t[i]==prev?mult+1:1;prev=t[i];v*=var(t[i])*mult;}
 long double q=(abs(c)+1e-8L*a)*(abs(c)+1e-8L*a)*v*(1+1e-8L);assert(isfinite(q)&&q>=0);
 normsum[z][e][m]+=q;counts[z][e][m]++;
 if(z==0){for(int r=1;r<=e;r++)for(int mask=0;mask<(1<<e);mask++)if(__builtin_popcount((unsigned)mask)==r){
  array<int,3>p{};for(int j=0;j<e;j++)if(mask>>j&1){auto x=M[t[j]];p[0]+=x.x;p[1]+=x.y;p[2]+=x.z;}blockU[e][m][r][p]+=q/comb(e,r);
 }}else{
  // contracting output with another projected vector; partition by remaining total momentum.
  for(int xmask=0;xmask<(1<<e);xmask++)for(int nmask=0;nmask<(1<<m);nmask++){
   int r=__builtin_popcount((unsigned)xmask),b=__builtin_popcount((unsigned)nmask);
   auto x=M[k];array<int,3>p{x.x,x.y,x.z};
   for(int j=0;j<e;j++)if(xmask>>j&1){auto t0=M[t[j]];p[0]-=t0.x;p[1]-=t0.y;p[2]-=t0.z;}
   for(int j=0;j<m;j++)if(nmask>>j&1){auto t0=M[t[e+j]%N];p[0]-=t0.x;p[1]-=t0.y;p[2]-=t0.z;}
   blockV[e][m][r][b][p]+=q/(comb(e,r)*comb(m,b));
  }
 }
}
int main(){
 assert(numeric_limits<long double>::digits>=64&&numeric_limits<long double>::is_iec559&&fegetround()==FE_TONEAREST);
 int n;cin>>n;assert(n==N);for(int i=0;i<N;i++){Mode m;cin>>m.x>>m.y>>m.z>>m.K;m.Q=m.K+1;M.push_back(m);idx[{m.x,m.y,m.z}]=i;}
 long long raw=0,lower=0;for(int i=0;i<R;i++)for(int j=i;j<R;j++)for(int l=j;l<R;l++){
  auto a=M[i%N],b=M[j%N],c=M[l%N];auto it=idx.find({a.x+b.x+c.x,a.y+b.y+c.y,a.z+b.z+c.z});if(it==idx.end())continue;
  int t[3]={i,j,l};int mult=(i==l?1:(i==j||j==l?3:6)),k=it->second;
  I y=1,x=1;for(int u:t){y*=u<N?1000-M[u].Q:1000;x*=u<N?1:0;}
  for(int z=0;z<2;z++){I nu=I(mult)*(y+(z==0?-1:1)*I(1000000000)*x);if(!nu)continue;raw++;long double v=(long double)nu/1000000000.L;
   norm(z,t,3,k,v,abs(v));
   for(int u=0;u<3;u++)for(int w=u+1;w<3;w++)if(rev(t[u])==t[w]){int r=3-u-w;auto &q=low[z][{k,t[r]}];long double a=v*var(t[u]);q.v+=a;q.a+=abs(a);lower++;}
  }
 }
 for(int z=0;z<2;z++)for(auto [p,q]:low[z]){int t[1]={p.second};norm(z,t,1,p.first,q.v,q.a);}
 cerr<<"raw "<<raw<<" lower "<<lower<<endl;
 cout<<setprecision(24)<<"{\"raw\":"<<raw<<",\"lower\":"<<lower<<",\"rows\":[";
 bool comma=false;for(int z=0;z<2;z++)for(int e=0;e<=3;e++)for(int m=0;m<=3-e;m++)if(counts[z][e][m]){
  if(comma)cout<<",";comma=true;cout<<"{\"vector\":"<<z<<",\"source\":"<<e<<",\"noise\":"<<m<<",\"variance\":"<<normsum[z][e][m]*(1+1e-8L)<<",\"count\":"<<counts[z][e][m]<<",\"B\":[";
  bool cm=false;
  if(z==0){cout<<"[0,0,"<<normsum[z][e][m]*(1+1e-8L)<<"]";cm=true;for(int r=1;r<=e;r++){long double v=0;for(auto [k,q]:blockU[e][m][r])v=max(v,q);cout<<",["<<r<<",0,"<<v*(1+1e-8L)<<"]";}}
  else for(int r=0;r<=e;r++)for(int b=0;b<=m;b++){long double v=0;for(auto [k,q]:blockV[e][m][r][b])v=max(v,q);if(cm)cout<<",";cm=true;cout<<"["<<r<<","<<b<<","<<v*(1+1e-8L)<<"]";}
  cout<<"]}";
 }cout<<"]}\n";
}
