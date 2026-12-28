// First-order deterministic residual signed quadratic leading Gaussian static moment.
// No gate, finite-step residual, or actual propagation bound implied.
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
using namespace std; using U=uint64_t;
constexpr int N=123;
struct Mode{int x,y,z,K;};Mode M[N];int id[19][19][19];
int find(int x,int y,int z){if(abs(x)>9||abs(y)>9||abs(z)>9)return -1;return id[x+9][y+9][z+9];}
long double s(int i){return 5.L/(5*M[i].K+9);}
struct Mom{long double v=0,ab=0;};
using P=unordered_map<U,Mom>; using G=array<P,6>;
long long calls=0;
U pack(int*t,int n){sort(t,t+n);U k=0;for(int j=0;j<n;j++)k=(k<<7)|t[j];return k;}
void unpack(U k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&127;k>>=7;}}
void ins(P & A,int*t,int n,long double v,long double ab){if(!ab)return;auto &z=A[pack(t,n)];z.v+=v;z.ab+=ab;calls++;}
struct Fterm{int i,j;long double c,ab;};vector<Fterm> F[N];using Tri=array<int,3>;vector<Tri> Nc[N];
G rr(int k){G A;int i[]={k};ins(A[1],i,1,.7L,.7L);for(auto t:Nc[k]){int u[]={t[0],t[1],t[2]};ins(A[3],u,3,-1.L/6,1.L/6);}return A;}
void mulx(G &A,const G &B,int i,long double c){for(int d=0;d<5;d++)for(auto[k,z]:B[d]){int t[6];unpack(k,t,d);t[d]=i;ins(A[d+1],t,d+1,c*z.v,abs(c)*z.ab);}}
G deriv(const G&A){G B;for(int d=1;d<=4;d++)for(auto[k,z]:A[d]){int t[6];unpack(k,t,d);for(int j=0;j<d;j++)for(auto f:F[t[j]]){int tt[6],ii=0;for(int l=0;l<d;l++)if(l!=j)tt[ii++]=t[l];tt[ii++]=f.i;tt[ii++]=f.j;if(f.i>=0){ins(B[d+1],tt,d+1,f.c*z.v,f.ab*z.ab);}else{ins(B[d-1],tt,d-1,f.c*z.v,f.ab*z.ab);}}}return B;}
void wick_rec(int*t,int n,int i,int used,int*L,int l,long double v,long double ab,G &B,int mx){
 if(i==n){if(l<=mx) {int ll[6];copy(L,L+l,ll);ins(B[l],ll,l,v,ab);}return;}
 if(used&(1<<i)){wick_rec(t,n,i+1,used,L,l,v,ab,B,mx);return;}
 if(l<mx){L[l]=t[i];wick_rec(t,n,i+1,used,L,l+1,v,ab,B,mx);}
 for(int j=i+1;j<n;j++)if(!(used&(1<<j))&&122-t[i]==t[j])wick_rec(t,n,i+1,used|(1<<j),L,l,v*s(t[i]),ab*s(t[i]),B,mx);
}
G wick(const G&A,int mx){G B;for(int n=0;n<6;n++)for(auto[k,z]:A[n]){int t[6],L[6];unpack(k,t,n);wick_rec(t,n,0,0,L,0,z.v,z.ab,B,mx);}return B;}
long double wgt(int*t,int d){long double w=1;int p=-1,m=0;for(int j=0;j<d;j++){m=t[j]==p?m+1:1;p=t[j];w*=m*s(p);}return w;}
Mom dot(const G&A,const G&B){Mom out;for(int d=0;d<6;d++)for(auto[k,z]:A[d]){int t[6],r[6];unpack(k,t,d);for(int j=0;j<d;j++)r[j]=122-t[j];auto hit=B[d].find(pack(r,d));if(hit==B[d].end())continue;auto y=hit->second;auto w=wgt(t,d);out.v+=z.v*y.v*w;out.ab+=z.ab*y.ab*w;}return out;}
int main(){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream in("MH_LOCAL5_MODES.txt");int n;in>>n;assert(n==N);fill(&id[0][0][0],&id[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){int v;in>>M[i].x>>M[i].y>>M[i].z>>M[i].K>>v;id[M[i].x+9][M[i].y+9][M[i].z+9]=i;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){auto p=M[i],q=M[j];int k=find(p.x+q.x,p.y+q.y,p.z+q.z);int f=-9*(p.x*q.x+p.y*q.y+p.z*q.z);if(k>=0&&f)F[k].push_back({i,j,f/50.L,abs(f)/50.L});for(int l=0;l<N;l++){auto r=M[l];int w=find(p.x+q.x+r.x,p.y+q.y+r.y,p.z+q.z+r.z);if(w>=0)Nc[w].push_back({i,j,l});}}
 ifstream hin("MH_WEAK_B_FOURSTEP_LEADING_HGRAD.txt");int hn;hin>>hn;assert(hn>0);
 for(int j=0;j<hn;j++){int k,d,i,l;long double v,ab;hin>>k>>d>>i>>l>>v>>ab;assert(hin&&ab>=abs(v)*(1-1e-15L)&&(d==0||d==2));F[k].push_back({d?i:-1,d?l:-1,-v,ab*(1+1e-15L)});}
 long double cc[3]={-32214523903207487.L/100000000000000000.L,55769820959041455.L/1000000000000000000.L,-9450461216465383.L/10000000000000000.L};
 int t[3]={find(1,0,0),find(1,1,0),find(-2,-1,0)};long double D[3];for(int l=0;l<3;l++)D[l]=(10000-(10*M[t[l]].K+17))/10000.L;
 Mom total;cout<<setprecision(18)<<"{\"legs\":[";
 for(int l=0;l<3;l++){int ip=(l+1)%3,iq=(l+2)%3,p=t[ip],q=t[iq],r=t[l];G A,B=rr(r);mulx(A,rr(q),p,D[ip]);mulx(A,rr(p),q,D[iq]);G Aw=wick(A,4),Bw=wick(B,3),dAw=wick(deriv(A),3),dBw=wick(deriv(B),4);
  Mom v=dot(Aw,dBw),w=dot(Bw,dAw);long double c=cc[l]*(2+D[ip]*D[iq]+D[l]);total.v+=c*(v.v-w.v);total.ab+=abs(c)*(v.ab+w.ab);
  if(l)cout<<",";cout<<"{\"leg\":"<<l<<",\"a_Dfb\":"<<(double)v.v<<",\"b_Dfa\":"<<(double)w.v<<",\"weighted\":"<<(double)(c*(v.v-w.v))<<"}";cerr<<"leg "<<l<<" calls "<<calls<<endl;
 }
 assert(calls<100000000);
 cout<<"],\"raw_calls\":"<<calls<<",\"mean_without_h3\":"<<(double)total.v<<",\"abs_mass\":"<<(double)total.ab<<",\"mean_lower\":"<<nextafter((double)(total.v-1e-8L*total.ab),-numeric_limits<double>::infinity())<<",\"mean_upper\":"<<nextafter((double)(total.v+1e-8L*total.ab),numeric_limits<double>::infinity())<<"}"<<endl;
}
