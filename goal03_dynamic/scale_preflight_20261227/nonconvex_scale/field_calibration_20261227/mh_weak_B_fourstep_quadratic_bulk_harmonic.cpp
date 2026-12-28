// Orbit-before-abs first nonlinear U × harmonic U gate mean wedge.
// Direct pair or twin independent Gaussian proposals sharing source.
// Actual nonlinear proposal mean shift priced separately via guarded strata.
#include <array>
#include <vector>
#include <unordered_map>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <cmath>
#include <cfenv>
#include <cassert>
#include <cstdint>
using namespace std;using U=uint64_t;
constexpr int N=123,deg=5;struct Mode{int x,y,z,K;};Mode M[N];int ID[19][19][19];
int find(int x,int y,int z){if(abs(x)>9||abs(y)>9||abs(z)>9)return -1;return ID[x+9][y+9][z+9];}
int rev(int i){return i/N*N+122-i%N;}
bool twin;
long double cov(int i){return i<N?5.L/(5*M[i].K+9):twin?.001L:.002L;}
long double d0(int i){return (1000-(M[i].K+1))/1000.L;}
long double d(int i){return (10000-(10*M[i].K+17))/10000.L;}
struct Mom{long double v=0,ab=0;};unordered_map<U,Mom> raw[6];unordered_map<U,Mom> Wick[6];
long long rc=0,ec=0,wc=0;
U pack(int*t,int n){sort(t,t+n);U u=0;for(int i=0;i<n;i++)u=(u<<9)|t[i];return u;}
void unpack(U k,int*t,int n){for(int i=n-1;i>=0;i--){t[i]=k&511;k>>=9;}}
using Tri=array<int,3>;vector<Tri>C[N];
void add(int*t,int n,long double c){int u[5],r[5];copy(t,t+n,u);for(int j=0;j<n;j++)r[j]=rev(t[j]);for(int i=0;i<2;i++){U k=pack(i?r:u,n);auto &z=raw[n][k];z.v+=c/2;z.ab+=abs(c)/2;rc++;}}
void legs(int p,int q,int r,long double c,int orient){
 // V(X,Y)=conj(p_a(X)) U_b(Y)−conj(U_a(Y)) p_b(X).
 // orient is swapping endpoints, not changing sign.
 int x=orient>0?0:N,y=orient>0?N:0;
 long double A=1-d0(p)*d0(q),B=1-d0(r),r0=.045L;
 long double ca=.0007L*(d(p)+d(q))+r0*A,cb=.001L*(.7L+r0*(M[r].K+1));
 int u[]={p+x,q+x,r+y};add(u,3,c*ca*B);
 int v[]={p+y,q+y,r+x};add(v,3,-c*A*cb);
 for(auto t:C[r]){int z[5]={p+y,q+y,t[0]+x,t[1]+x,t[2]+x};add(z,5,-c*A*(r0-1)/6000);}
 for(int j=0;j<2;j++){int k=j?p:q,o=j?q:p;for(auto t:C[k]){int z[5]={o+x,t[0]+x,t[1]+x,t[2]+x,r+y};add(z,5,c*B*(-d(o)+r0*d0(o))/6000);}}
}
void wick(int*t,int n,int i,int used,int*L,int l,long double v,long double ab){
 if(i==n){int x[5];copy(L,L+l,x);auto &m=Wick[l][pack(x,l)];m.v+=v;m.ab+=ab;wc++;return;}
 if(used&(1<<i)){wick(t,n,i+1,used,L,l,v,ab);return;}
 L[l]=t[i];wick(t,n,i+1,used,L,l+1,v,ab);
 for(int j=i+1;j<n;j++)if(!(used&(1<<j))&&rev(t[i])==t[j])wick(t,n,i+1,used|(1<<j),L,l,v*cov(t[i]),ab*cov(t[i]));
}
void expand(int*t,int*iout,int n,int nd,long double v,long double ab){
 if(n==nd){int L[5];wick(iout,nd,0,0,L,0,v,ab);ec++;return;}
 int k=t[n]%N,block=t[n]/N;
 if(!twin&&!block){iout[n]=k;expand(t,iout,n+1,nd,v,ab);return;}
 iout[n]=k;expand(t,iout,n+1,nd,v*d0(k),ab*d0(k));
 iout[n]=k+N;expand(t,iout,n+1,nd,v,ab);
 if(twin){iout[n]=k+2*N;expand(t,iout,n+1,nd,v*(block?1:-1),ab);}
}
int main(int argc,char**argv){
 assert(argc==3);twin=string(argv[1])=="twin";string weight=argv[2];
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream in("MH_LOCAL5_MODES.txt");int n;in>>n;assert(n==N);fill(&ID[0][0][0],&ID[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){int z;in>>M[i].x>>M[i].y>>M[i].z>>M[i].K>>z;ID[M[i].x+9][M[i].y+9][M[i].z+9]=i;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){auto p=M[i],q=M[j],r=M[k];int z=find(p.x+q.x+r.x,p.y+q.y+r.y,p.z+q.z+r.z);if(z>=0)C[z].push_back({i,j,k});}
 long double cc[3]={-32214523903207487.L/100000000000000000.L,55769820959041455.L/1000000000000000000.L,-9450461216465383.L/10000000000000000.L};
 int cam[3][3]={{1,0,0},{1,1,0},{-2,-1,0}};int per[3]={0,1,2};
 do{for(int s=0;s<8;s++){int cam0[3];for(int l=0;l<3;l++){int v[3];for(int k=0;k<3;k++)v[k]=((s>>k)&1?-1:1)*cam[l][per[k]];cam0[l]=find(v[0],v[1],v[2]);}
 for(int l=0;l<3;l++){int p=cam0[(l+1)%3],q=cam0[(l+2)%3],r=cam0[l];long double c=cc[l]/48;if(weight=="outer")c*=d(p)*d(q)+d(r);
 legs(p,q,r,c,1);}
 }}while(next_permutation(per,per+3));
 long long count=raw[3].size()+raw[5].size();cerr<<"raw count "<<count<<" "<<rc<<endl;
 for(int nd:{3,5})for(auto[k,z]:raw[nd]){int t[5],o[5];unpack(k,t,nd);expand(t,o,0,nd,z.v,z.ab);}
 cerr<<"expanded "<<ec<<" Wick calls "<<wc<<" sizes "<<Wick[1].size()<<" "<<Wick[3].size()<<" "<<Wick[5].size()<<endl;
 assert(wc<1000000000LL&&ec<1000000000LL&&rc<1000000000LL);
 long double norms[6][6][6]={};
 for(int l=0;l<=5;l++)for(auto[k,z]:Wick[l]){int t[5],ct[3]={};unpack(k,t,l);long double v=1;int old=-1,m=0;for(int j=0;j<l;j++){ct[t[j]/N]++;m=t[j]==old?m+1:1;old=t[j];v*=m*cov(old);}
 long double a=abs(z.v)+1e-8L*z.ab;norms[ct[0]][ct[1]][ct[2]]+=a*a*v*(1+1e-8L);}
 cout<<setprecision(19)<<"{\"twin\":"<<(twin?"true":"false")<<",\"weight\":\""<<weight<<"\",\"raw_count\":"<<count<<",\"raw_calls\":"<<rc<<",\"expanded_calls\":"<<ec<<",\"wick_calls\":"<<wc<<",\"norms\":[";
 bool start=true;for(int d=0;d<=5;d++)for(int h=0;h<=5;h++)for(int j=0;j<=5;j++)if(norms[d][h][j]>0){if(!start)cout<<",";start=false;cout<<"{\"d\":"<<d<<",\"H\":"<<h<<",\"W\":"<<j<<",\"norm2_upper\":"<<nextafter((double)(norms[d][h][j]*(1+1e-8L)),numeric_limits<double>::infinity())<<"}";}
 cout<<"]}"<<endl;
}
