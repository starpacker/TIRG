// Conditional Gaussian source polynomial of the already frozen 18 signed
// bilinear residual corrections, linear proposal y_l=(1-hQ)x+eta.
// Genuine gates and nonlinear mean shift are separate.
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
using namespace std;using Key=uint64_t;
constexpr int N=123,MAX=6;int K[N];
struct Mom{long double v=0,ab=0;};
using Map=unordered_map<Key,Mom>;using Poly=array<Map,7>;
struct Term{int n,t[MAX];Mom c;};
Poly raw,chaos;long long calls=0,covcalls=0,wcalls=0;long double ds[N];constexpr long double va=.002L;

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
void multerms(Poly&out,const Term&a,const Term&b,long double scale){
 int t[MAX];copy(a.t,a.t+a.n,t);copy(b.t,b.t+b.n,t+a.n);
 add(out,t,a.n+b.n,scale*a.c.v*b.c.v,abs(scale)*a.c.ab*b.c.ab);calls++;
}
vector<Term> asvec(const Poly&p){vector<Term>A;for(int n=0;n<=3;n++)for(auto[k,v]:p[n]){Term t;t.n=n;unpack(k,t.t,n);t.c=v;A.push_back(t);}return A;}
vector<Term> qdiff(const vector<Term>&A){
 Poly B;
 for(auto&t:A){
  // noncontracted coefficient prod d−1; use absolute mass conservatively
  long double d=1;for(int i=0;i<t.n;i++)d*=ds[t.t[i]];
  add(B,t.t,t.n,t.c.v*(d-1),t.c.ab*(abs(d)+1));
  // any degree<=3 can have at most one internal noise contraction.
  for(int i=0;i<t.n;i++)for(int j=i+1;j<t.n;j++)if(neg(t.t[i])==t.t[j]){
   int L[MAX],l=0;long double co=va;
   for(int k=0;k<t.n;k++)if(k!=i&&k!=j){L[l++]=t.t[k];co*=ds[t.t[k]];}
   add(B,L,l,t.c.v*co,t.c.ab*co);
  }
 }
 return asvec(B);
}
void cov_rec(int*t,int n,int split,int pos,int used,int*L,int l,long double v,long double ab,bool cross){
 if(pos==n){if(cross){add(raw,L,l,-.5L*v,.5L*ab);covcalls++;}return;}
 if(used&(1<<pos)){cov_rec(t,n,split,pos+1,used,L,l,v,ab,cross);return;}
 L[l]=t[pos];cov_rec(t,n,split,pos+1,used,L,l+1,v*ds[t[pos]],ab*ds[t[pos]],cross);
 for(int j=pos+1;j<n;j++)if(!(used&(1<<j))&&neg(t[pos])==t[j])cov_rec(t,n,split,pos+1,used|(1<<j),L,l,v*va,ab*va,cross||(pos<split&&j>=split));
}
void wick_rec(int*t,int n,int pos,int used,int*L,int l,long double v,long double ab){
 if(pos==n){add(chaos,L,l,v,ab);wcalls++;return;}
 if(used&(1<<pos)){wick_rec(t,n,pos+1,used,L,l,v,ab);return;}
 L[l]=t[pos];wick_rec(t,n,pos+1,used,L,l+1,v,ab);
 for(int j=pos+1;j<n;j++)if(!(used&(1<<j))&&neg(t[pos])==t[j])wick_rec(t,n,pos+1,used|(1<<j),L,l,v*s(t[pos]),ab*s(t[pos]));
}
int main(){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream m("MH_LOCAL5_MODES.txt");int nn;m>>nn;assert(nn==N);for(int i=0;i<N;i++){int x,y,z,v;m>>x>>y>>z>>K[i]>>v;xyz[i][0]=x;xyz[i][1]=y;xyz[i][2]=z;ds[i]=(1000-K[i]-1)/1000.L;}
 buildrot();ifstream f("MH_WEAK_B_FOURSTEP_DAMP_DUAL_POLY.txt");f>>nn;assert(nn==18);
 for(int t=0;t<nn;t++){
  int leg,kind,i;f>>leg>>kind>>i;auto A=read(f,true),An=read(f,true),G=read(f,false);auto qa=qdiff(A),qg=qdiff(G);
  // first source product <A_i-A_{i+1},G> and mean increment product.
  for(auto&a:A)for(auto&g:G)multerms(raw,a,g,1);
  for(auto&a:An)for(auto&g:G)multerms(raw,a,g,-1);
  for(auto&a:qa)for(auto&g:qg)multerms(raw,a,g,-.5L);
  // conditional covariance of proposals: only matchings containing cross
  // pair(s) between the two original monomials.
  for(auto&a:A)for(auto&g:G){
   bool has=false;for(int p=0;p<a.n;p++)for(int q=0;q<g.n;q++)if(neg(a.t[p])==g.t[q])has=true;
   if(!has)continue;
   int u[MAX],L[MAX];copy(a.t,a.t+a.n,u);copy(g.t,g.t+g.n,u+a.n);
   cov_rec(u,a.n+g.n,a.n,0,0,L,0,a.c.v*g.c.v,a.c.ab*g.c.ab,false);
  }
  cerr<<"term "<<t<<" cumulative raw product calls "<<calls<<" cov "<<covcalls<<" distinct6 "<<raw[6].size()<<endl;
 }
 // Full physical cubic projection before Wick. 48 signed permutations;
 // projections preserve source Gaussian and physical Gibbs expectation.
 Poly projected;
 for(int n=0;n<=MAX;n++)for(auto[k,v]:raw[n]){
  int t[MAX],u[MAX];unpack(k,t,n);
  for(int r=0;r<48;r++){for(int j=0;j<n;j++)u[j]=rot[r][t[j]];add(projected,u,n,v.v/48,v.ab/48);}
 }
 for(int n=0;n<=MAX;n++)for(auto[k,v]:projected[n]){
  int t[MAX],L[MAX];unpack(k,t,n);wick_rec(t,n,0,0,L,0,v.v,v.ab);
 }
 assert(calls<500000000&&covcalls<500000000&&wcalls<1000000000);
 auto C0=chaos[0][0];long double v[7]{};
 for(int n=1;n<=MAX;n++)for(auto[k,a]:chaos[n]){
  int t[MAX];unpack(k,t,n);long double z=1;int p=-1,m=0;
  for(int j=0;j<n;j++){m=t[j]==p?m+1:1;p=t[j];z*=m*s(p);}
  long double c=abs(a.v)+1e-8L*a.ab;long double q=c*c*z*(1+1e-8L);assert(q==0||isnormal(q));v[n]+=q;
 }
 cout<<setprecision(19)<<"{\"scope\":\"full cubic projected conditional signed total linear Gaussian reference, not actual propagation/gate\",\"mean\":"<<(double)C0.v<<",\"mean_abs_mass\":"<<(double)C0.ab<<",\"mean_lower\":"<<nextafter((double)(C0.v-1e-8L*C0.ab),-numeric_limits<double>::infinity())<<",\"mean_upper\":"<<nextafter((double)(C0.v+1e-8L*C0.ab),numeric_limits<double>::infinity())<<",\"raw_calls\":"<<calls<<",\"cov_calls\":"<<covcalls<<",\"wick_calls\":"<<wcalls<<",\"variance_upper\":{";
 bool j=false;for(int n=1;n<=MAX;n++)if(v[n]){if(j)cout<<",";j=true;cout<<"\""<<n<<"\":"<<nextafter((double)(v[n]*(1+1e-8L)),numeric_limits<double>::infinity());}cout<<"}}\n";
}
