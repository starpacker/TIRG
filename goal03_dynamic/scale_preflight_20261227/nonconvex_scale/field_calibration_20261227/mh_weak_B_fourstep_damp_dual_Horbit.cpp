// Exact signed entire reference product noise target coefficient, all normal-noise
// pairings from low-degree frozen A/G increments. Complex norm upper.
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
using namespace std;using Key=uint64_t;constexpr int N=123,MAX=6;
int K[N];long double ds[N];constexpr long double va=.002L;struct Mom{long double v=0,ab=0;};
using Map=unordered_map<Key,Mom>;using Poly=array<Map,7>;
struct Term{int n,t[MAX];Mom c;};struct NT{int d,H,x[MAX],z[MAX];Mom c;};using NP=array<vector<NT>,4>;
Poly R;int TARGET=3;long long calls=0,pairs=0,wcalls=0;

int xyz[N][3],rot[48][N];
void buildrot(){
 int perm[3]={0,1,2};int l=0;
 do{for(int mask=0;mask<8;mask++){
  for(int i=0;i<N;i++){
   int v[3];for(int j=0;j<3;j++)v[j]=xyz[i][perm[j]]*((mask&(1<<j))?-1:1);
   int r=-1;for(int k=0;k<N;k++)if(xyz[k][0]==v[0]&&xyz[k][1]==v[1]&&xyz[k][2]==v[2]){r=k;break;}assert(r>=0);rot[l][i]=r;
  }l++;
 }}while(next_permutation(perm,perm+3));
 assert(l==48);
 for(int l=0;l<48;l++)for(int i=0;i<N;i++)assert(rot[l][122-i]==122-rot[l][i]&&K[rot[l][i]]==K[i]);
}

int neg(int i){return 122-i;}
long double s(int i){return 5.L/(5*K[i]+9);}
Key pack(int*t,int n){sort(t,t+n);Key k=0;for(int j=0;j<n;j++)k=(k<<7)|t[j];return k;}
void unpack(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&127;k>>=7;}}
void add(Poly&map,const int*t,int n,long double v,long double ab){
 if(!v&&!ab)return;assert(isfinite(v)&&isfinite(ab)&&ab>=0&&(v==0||isnormal(v))&&(ab==0||isnormal(ab)));
 int z[MAX];copy(t,t+n,z);auto &a=map[n][pack(z,n)];a.v+=v;a.ab+=ab;
}
vector<Term> read(istream&f,bool conj){int n;f>>n;vector<Term>A;A.reserve(n);for(int i=0;i<n;i++){Term t;f>>t.n;assert(t.n<=3);for(int j=0;j<t.n;j++){f>>t.t[j];assert(0<=t.t[j]&&t.t[j]<N);if(conj)t.t[j]=neg(t.t[j]);}sort(t.t,t.t+t.n);f>>t.c.v>>t.c.ab;assert(t.c.ab>=abs(t.c.v));A.push_back(t);}return A;}
NP expand(const vector<Term>&A){
 array<array<Map,4>,4>B; // d,H, key x slots then noise slots; order preserved groups
 auto ins=[&](int*d,int n,int*z,int H,long double v,long double ab){int x[MAX],y[MAX];copy(d,d+n,x);copy(z,z+H,y);sort(x,x+n);sort(y,y+H);Key key=0;for(int i=0;i<n;i++)key=(key<<7)|x[i];for(int i=0;i<H;i++)key=(key<<7)|y[i];auto&q=B[n][H][key];q.v+=v;q.ab+=ab;};
 for(auto&t:A)for(int mask=0;mask<(1<<t.n);mask++){
  int x[MAX],z[MAX],d=0,H=0;long double co=1;
  for(int i=0;i<t.n;i++)if(mask&(1<<i))z[H++]=t.t[i];else{x[d++]=t.t[i];co*=ds[t.t[i]];}
  if(H==0)ins(x,d,z,H,t.c.v*(co-1),t.c.ab*(co+1));
  else ins(x,d,z,H,t.c.v*co,t.c.ab*co);
  // one internal noise contraction maximum for original degree≤3.
  for(int i=0;i<H;i++)for(int j=i+1;j<H;j++)if(neg(z[i])==z[j]){
   int nz[MAX],n=0;for(int k=0;k<H;k++)if(k!=i&&k!=j)nz[n++]=z[k];
   ins(x,d,nz,n,t.c.v*co*va,t.c.ab*co*va);
  }
 }
 NP out;
 for(int d=0;d<=3;d++)for(int H=0;H<=3;H++)for(auto[k,v]:B[d][H]){
  NT t;t.d=d;t.H=H;t.c=v;int u[MAX];unpack(k,u,d+H);copy(u,u+d,t.x);copy(u+d,u+d+H,t.z);out[H].push_back(t);
 }
 return out;
}
void addjoint(Poly &R,const int*src,int d,const int*z,int H,long double v,long double ab){
 int t[MAX],y[MAX];copy(src,src+d,t);copy(z,z+H,y);sort(t,t+d);sort(y,y+H);Key k=0;for(int j=0;j<d;j++)k=(k<<7)|t[j];for(int j=0;j<H;j++)k=(k<<7)|y[j];auto&q=R[d][k];q.v+=v;q.ab+=ab;
}
void cross(const NT&a,const NT&b,int i,int used,int unmatched,int*left,int*src,long double v,long double ab){
 if(i==a.H){
  int n=unmatched;for(int j=0;j<b.H;j++)if(!(used&(1<<j)))left[n++]=b.z[j];
  if(n!=TARGET)return;
  addjoint(R,src,a.d+b.d,left,TARGET,v,ab);calls++;return;
 }
 if(unmatched<TARGET){left[unmatched]=a.z[i];cross(a,b,i+1,used,unmatched+1,left,src,v,ab);}
 for(int j=0;j<b.H;j++)if(!(used&(1<<j))&&neg(a.z[i])==b.z[j])cross(a,b,i+1,used|(1<<j),unmatched,left,src,v*va,ab*va);
}
void wick_rec(Poly&C,int*t,int n,int i,int used,int*L,int l,int*z,long double v,long double ab){
 if(i==n){addjoint(C,L,l,z,TARGET,v,ab);wcalls++;return;}
 if(used&(1<<i)){wick_rec(C,t,n,i+1,used,L,l,z,v,ab);return;}
 L[l]=t[i];wick_rec(C,t,n,i+1,used,L,l+1,z,v,ab);
 for(int j=i+1;j<n;j++)if(!(used&(1<<j))&&neg(t[i])==t[j])wick_rec(C,t,n,i+1,used|(1<<j),L,l,z,v*s(t[i]),ab*s(t[i]));
}
int main(int argc,char**argv){assert(argc==2);TARGET=atoi(argv[1]);assert(0<=TARGET&&TARGET<=6);
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream m("MH_LOCAL5_MODES.txt");int nn;m>>nn;assert(nn==N);for(int i=0;i<N;i++){int x,y,z,v;m>>x>>y>>z>>K[i]>>v;xyz[i][0]=x;xyz[i][1]=y;xyz[i][2]=z;ds[i]=(1000-K[i]-1)/1000.L;}
 buildrot();ifstream f("MH_WEAK_B_FOURSTEP_DAMP_DUAL_POLY.txt");f>>nn;assert(nn==18);
 for(int t=0;t<nn;t++){
  int l,k,i;f>>l>>k>>i;auto A=read(f,true),An=read(f,true),G=read(f,false);auto a=expand(A),b=expand(G);
  for(int H=0;H<=3;H++)for(int M=0;M<=3;M++)if(H+M>=TARGET&&((H+M-TARGET)%2)==0&&abs(H-M)<=TARGET){
   for(auto&p:a[H])for(auto&q:b[M]){int src[MAX];copy(p.x,p.x+p.d,src);copy(q.x,q.x+q.d,src+p.d);
    int L[MAX];cross(p,q,0,0,0,L,src,p.c.v*q.c.v,p.c.ab*q.c.ab);pairs++;
   }
  }
 }
 Poly projected;
 for(int d=0;d<=MAX-TARGET;d++)for(auto[k,v]:R[d]){
  int t[MAX],u[MAX];unpack(k,t,d+TARGET);
  for(int r=0;r<48;r++){for(int j=0;j<d+TARGET;j++)u[j]=rot[r][t[j]];addjoint(projected,u,d,u+d,TARGET,v.v/48,v.ab/48);}
 }
 long double v[7]{};Poly C;
 for(int d=0;d<=MAX-TARGET;d++)for(auto[k,z]:projected[d]){int t[MAX],L[MAX];unpack(k,t,d+TARGET);wick_rec(C,t,d,0,0,L,0,t+d,z.v,z.ab);}
 cerr<<"raw size ";for(int d=0;d<=MAX-TARGET;d++)cerr<<R[d].size()<<" ";cerr<<endl;
 for(int d=0;d<=MAX-TARGET;d++)for(auto[k,a]:C[d]){
  int t[MAX];unpack(k,t,d+TARGET);long double z=1;int p=-1,m=0;for(int k=0;k<d;k++){m=t[k]==p?m+1:1;p=t[k];z*=m*s(p);}
  p=-1;m=0;for(int k=d;k<d+TARGET;k++){m=t[k]==p?m+1:1;p=t[k];z*=m*va;}
  long double c=abs(a.v)+1e-8L*a.ab;long double q=c*c*z*(1+1e-8L);assert(q==0||isnormal(q));v[d]+=q;
 }
 assert(pairs<1000000000&&calls<1000000000&&wcalls<1000000000);
 cout<<setprecision(19)<<"{\"scope\":\"full cubic projected signed reference joint noise target coefficient\",\"pairs\":"<<pairs<<",\"target\":"<<TARGET<<",\"calls\":"<<calls<<",\"wick_calls\":"<<wcalls<<",\"variance_by_source_degree\":[";for(int d=0;d<=MAX-TARGET;d++)cout<<(d?",":"")<<nextafter((double)(v[d]*(1+1e-8L)),numeric_limits<double>::infinity());cout<<"]}"<<endl;
}
