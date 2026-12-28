#include <bits/stdc++.h>
#include <cfenv>
using namespace std;using I=__int128_t;using Key=uint64_t;constexpr int N=123,R=246;struct Mode{int x,y,z,K,Q;};vector<Mode> M;map<array<int,3>,int> idx;
int rev(int i){return i/N*N+N-1-i%N;}Key pack(int*t,int n){sort(t,t+n);Key k=0;for(int i=0;i<n;i++)k=(k<<8)|t[i];return k;}void unpack(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&255;k>>=8;}}
long double var(int i){return i<N?5.L/(5*M[i%N].K+12):1.L/500;}
struct Val{long double v=0,a=0;};map<Key,Val> low[5];constexpr long double den=48.L*1000000000000000.L; // 48*1000^5
long long calls=0,raw=0;long double sums[5][5]{};map<array<int,3>,long double> blocks[5][5][5];long long counts[5][5]{};
int fac(int k){int z=1;for(int i=2;i<=k;i++)z*=i;return z;}int choose(int n,int k){return fac(n)/fac(k)/fac(n-k);}
void norm(int*t,int n,long double c,long double a){
 int e=0,m=0,prev=-1,mult=0;long double z=1;
 for(int j=0;j<n;j++){int k=t[j];e+=k<N;m+=k>=N;mult=k==prev?mult+1:1;prev=k;z*=var(k)*mult;}
 long double q=(abs(c)+1e-8L*a)*(abs(c)+1e-8L*a)*z*(1+1e-8L);
 assert(isfinite(q)&&q>=0&&(q==0||q>1e-200L));sums[e][m]+=q;counts[e][m]++;
 for(int r=1;r<=e;r++)for(int mask=0;mask<(1<<e);mask++)if(__builtin_popcount((unsigned)mask)==r){
  array<int,3> p{};for(int j=0;j<e;j++)if(mask>>j&1){auto k=M[t[j]];p[0]+=k.x;p[1]+=k.y;p[2]+=k.z;}
  blocks[e][m][r][p]+=q/choose(e,r);
 }
}
void wick(int*t,int n,int j,int used,int*l,int m,long double c){
 if(j==n){if(m==n)return;Key k=pack(l,m);auto &v=low[m][k];v.v+=c;v.a+=abs(c);calls++;return;}
 if(used>>j&1){wick(t,n,j+1,used,l,m,c);return;}
 l[m]=t[j];wick(t,n,j+1,used,l,m+1,c);
 for(int k=j+1;k<n;k++)if(!(used>>k&1)&&rev(t[j])==t[k])wick(t,n,j+1,used|(1<<k),l,m,c*var(t[j]));
}
int main(){
 assert(numeric_limits<long double>::digits>=64&&numeric_limits<long double>::is_iec559&&fegetround()==FE_TONEAREST);
 int n;cin>>n;assert(n==N);for(int i=0;i<N;i++){Mode m;cin>>m.x>>m.y>>m.z>>m.K;m.Q=m.K+1;M.push_back(m);idx[{m.x,m.y,m.z}]=i;}
 for(int a=0;a<R;a++)for(int b=a;b<R;b++)for(int c=b;c<R;c++){
  auto A=M[a%N],B=M[b%N],C=M[c%N];auto it=idx.find({-A.x-B.x-C.x,-A.y-B.y-C.y,-A.z-B.z-C.z});if(it==idx.end())continue;
  for(int d:{it->second,it->second+N})if(d>=c){
   int t[4]={a,b,c,d};int mult=24,rm=1,prev=-1;I xm[4],dn[4],yn[4],qq[4];
   for(int i=0;i<4;i++){if(t[i]==prev)rm++;else rm=1;mult/=rm;prev=t[i];qq[i]=M[t[i]%N].Q;xm[i]=t[i]<N?1:0;dn[i]=t[i]<N?-qq[i]:1000;yn[i]=t[i]<N?1000-qq[i]:1000;}
   I s1=0,s4=0,dp=1,yp=1,xp=1,qs=0;
   for(int j=0;j<4;j++){I p=xm[j],q=qq[j]*qq[j]*yn[j];for(int k=0;k<4;k++)if(k!=j){p*=dn[k];q*=xm[k];}s1+=p;s4+=q;dp*=dn[j];yp*=yn[j];xp*=xm[j];qs+=qq[j];}
   I num=I(mult)*(1000000*s1+2000*dp-qs*(yp-I(1000000000000LL)*xp)
#ifndef P_LOCAL
   +1000000*s4
#endif
   );
   if(!num)continue;assert(num<(I(1)<<62)&&num>-(I(1)<<62));raw++;
   long double co=(long double)num/den;norm(t,4,co,abs(co));int l[4];wick(t,4,0,0,l,0,co);
  }
 }
#ifdef PLUS_HARMONIC
 for(int i=0;i<N;i++)for(int a=0;a<2;a++)for(int b=0;b<2;b++){
  long double q=M[i].Q,co;
  if(a==0&&b==0)co=-q*q*((1000-q)*(1000-q)-1000000.L)/4000000000.L;
  else if(a==1&&b==1)co=-q*q/4000.L;
  else co=-q*q*(1000-q)/4000000.L;
  int t[2]={i+a*N,N-1-i+b*N};Key k=pack(t,2);auto &v=low[2][k];v.v+=co;v.a+=abs(co);
  if(rev(t[0])==t[1]){auto &x=low[0][0];long double w=co*var(t[0]);x.v+=w;x.a+=abs(w);}
 }
#endif
 for(int n:{0,2})for(auto [k,a]:low[n]){int t[4];unpack(k,t,n);norm(t,n,a.v,a.a);}
 cerr<<"raw "<<raw<<" lower calls "<<calls<<endl;
 cout<<setprecision(24)<<"{\"raw\":"<<raw<<",\"lower_calls\":"<<calls<<",\"rows\":[";
 bool add=false;for(int e=0;e<=4;e++)for(int m=0;m<=4-e;m++)if(counts[e][m]){
  if(add)cout<<",";add=true;cout<<"{\"source\":"<<e<<",\"noise\":"<<m<<",\"count\":"<<counts[e][m]<<",\"variance\":"<<sums[e][m]*(1+1e-8L)<<",\"B\":["<<sums[e][m]*(1+1e-8L);
  for(int r=1;r<=e;r++){long double v=0;for(auto [k,x]:blocks[e][m][r])v=max(v,x);cout<<","<<v*(1+1e-8L);}cout<<"]}";
 }cout<<"]}\n";
}
