// Exact original MH log gate harmonic + local quartic, linear reference y_l.
// Also exact canonical low-mode partial derivatives by y (eta).
#include <array>
#include <vector>
#include <unordered_map>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <limits>
#include <cmath>
#include <cassert>
#include <cfenv>
#include <cstdint>
using namespace std;using Key=uint64_t;using Int=int64_t;using I128=__int128_t;
constexpr int N=123;struct Mode{int x,y,z,K,Q,vis;};Mode M[N];int id[19][19][19];
int find(int x,int y,int z){if(abs(x)>9||abs(y)>9||abs(z)>9)return -1;return id[x+9][y+9][z+9];}
int rev(int i){return i/N*N+122-i%N;}
long double s(int i){return i<N?5.L/(5*M[i].K+9):.002L;}
struct Mom{long double v=0,ab=0;};unordered_map<Key,Int> raw4,raw2;using Map=unordered_map<Key,Mom>;array<Map,5>C;long long calls=0,wcalls=0;
constexpr long double DEN=48000000000000000.L; // 48*1000^5
Key pack(int*t,int n){sort(t,t+n);Key k=0;for(int j=0;j<n;j++)k=(k<<8)|t[j];return k;}
void unpack(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&255;k>>=8;}}
void rawadd(unordered_map<Key,Int>&R,int*t,int n,I128 c){if(!c)return;auto&v=R[pack(t,n)];I128 k=I128(v)+c;assert(k>=numeric_limits<Int>::min()&&k<=numeric_limits<Int>::max());v=(Int)k;calls++;}
void wick_rec(int*t,int n,int i,int used,int*L,int l,long double v,long double ab){
 if(i==n){int z[4];copy(L,L+l,z);auto&q=C[l][pack(z,l)];q.v+=v;q.ab+=ab;wcalls++;return;}
 if(used&(1<<i)){wick_rec(t,n,i+1,used,L,l,v,ab);return;}
 L[l]=t[i];wick_rec(t,n,i+1,used,L,l+1,v,ab);
 for(int j=i+1;j<n;j++)if(!(used&(1<<j))&&rev(t[i])==t[j])wick_rec(t,n,i+1,used|(1<<j),L,l,v*s(t[i]),ab*s(t[i]));
}
using P=array<Map,5>;
void norm(P&C,long double z[5][5]){
 for(int n=0;n<=4;n++)for(auto[k,a]:C[n]){
  int t[4];unpack(k,t,n);long double p=1;int d=0,m=0,prev=-1;for(int j=0;j<n;j++){int u=t[j];d+=u<N;m=u==prev?m+1:1;prev=u;p*=m*s(u);}
  long double c=abs(a.v)+1e-8L*a.ab,q=c*c*p*(1+1e-8L);assert(q==0||isnormal(q));z[d][n-d]+=q;
 }
}
int main(){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream in("MH_LOCAL5_MODES.txt");int n;in>>n;assert(n==N);fill(&id[0][0][0],&id[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){auto&m=M[i];in>>m.x>>m.y>>m.z>>m.K>>m.vis;m.Q=m.K+1;id[m.x+9][m.y+9][m.z+9]=i;}
 // Harmonic term h/4 Σ Q² (x_k x_-k - y_k y_-k).
 for(int i=0;i<N;i++){int j=rev(i);int Q=M[i].Q;
  int t[2]={i,j};rawadd(raw2,t,2,I128(12)*1000000000000LL*Q*Q);
  for(int mask=0;mask<4;mask++){int p=mask&1?1000:1000-Q,q=mask&2?1000:1000-Q;int u[2]={i+(mask&1?N:0),j+(mask&2?N:0)};
   rawadd(raw2,u,2,-I128(12)*1000000LL*Q*Q*p*q);}
 }
 // Raw degree4: <x Δ³>/12 + <Δ⁴>/24 -h/12 <Qy*y³-Qx*x³>.
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  int d=find(-M[a].x-M[b].x-M[c].x,-M[a].y-M[b].y-M[c].y,-M[a].z-M[b].z-M[c].z);if(d<c)continue;
  int t[4]={a,b,c,d};int qs[4]={M[a].Q,M[b].Q,M[c].Q,M[d].Q};int qsum=qs[0]+qs[1]+qs[2]+qs[3];
  int mult=24,pr=-1,r=0;for(int j=0;j<4;j++){if(t[j]==pr){r++;mult/=r;}else r=1;pr=t[j];}
  for(int mask=0;mask<16;mask++){
   int dx[4],yy[4],z[4];for(int j=0;j<4;j++){bool u=mask&(1<<j);dx[j]=u?1000:-qs[j];yy[j]=u?1000:1000-qs[j];z[j]=t[j]+(u?N:0);}
   I128 num=0;
   for(int j=0;j<4;j++)if(!(mask&(1<<j))){I128 q=1000000;for(int k=0;k<4;k++)if(k!=j)q*=dx[k];num+=q;}
   I128 p=2000,q=-qsum;for(int j=0;j<4;j++){p*=dx[j];q*=yy[j];}num+=p+q;
   if(mask==0)num+=I128(qsum)*1000000000000LL;
   rawadd(raw4,z,4,num*mult);
  }
 }
 cerr<<"raw calls "<<calls<<" sizes "<<raw2.size()<<" "<<raw4.size()<<endl;
 for(int n:{2,4}){auto&R=n==2?raw2:raw4;for(auto[k,v]:R){if(!v)continue;int t[4],L[4],r[4];unpack(k,t,n);for(int j=0;j<n;j++)r[j]=rev(t[j]);assert(R.at(pack(r,n))==v);long double c=(long double)v/DEN;wick_rec(t,n,0,0,L,0,c,abs(c));}}
 assert(calls<100000000&&wcalls<100000000);long double ell[5][5]{};norm(C,ell);
 auto print=[&](long double x[5][5]){cout<<"[";bool f=true;for(int d=0;d<=4;d++)for(int H=0;H<=4-d;H++)if(x[d][H]){if(!f)cout<<",";f=false;cout<<"{\"d\":"<<d<<",\"H\":"<<H<<",\"norm2_upper\":"<<nextafter((double)(x[d][H]*(1+1e-8L)),numeric_limits<double>::infinity())<<"}";}cout<<"]";};
 cout<<setprecision(19)<<"{\"scope\":\"linear proposal local harmonic+quartic log gate only (excludes N^2 term)\",\"raw_calls\":"<<calls<<",\"wick_calls\":"<<wcalls<<",\"ell\":";print(ell);cout<<",\"derivatives\":[";
 int cam[3]={find(1,0,0),find(1,1,0),find(-2,-1,0)};
 for(int l=0;l<3;l++){P D;int j=rev(cam[l])+N;
  for(int n=1;n<=4;n++)for(auto[k,v]:C[n]){int t[4];unpack(k,t,n);for(int p=0;p<n;p++)if(t[p]==j){int L[4],m=0;for(int q=0;q<n;q++)if(q!=p)L[m++]=t[q];auto&a=D[m][pack(L,m)];a.v+=v.v;a.ab+=v.ab;}}
  long double z[5][5]{};norm(D,z);if(l)cout<<",";print(z);
 }cout<<"]}"<<endl;
}
