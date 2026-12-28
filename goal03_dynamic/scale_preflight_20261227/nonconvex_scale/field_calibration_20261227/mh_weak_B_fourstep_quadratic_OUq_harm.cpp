// Signed orbit V for quartic log-gate derivative OU inverse × harmonic rho U.
// Abstract endpoints X (block0), Y (block1), inner Gaussian ξ (block2).
// Actual outer mean shift priced separately; actual inner shift also separate.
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
constexpr int N=123;struct Mode{int x,y,z,K,Q;};Mode M[N];int ID[19][19][19];
int find(int x,int y,int z){if(abs(x)>9||abs(y)>9||abs(z)>9)return -1;return ID[x+9][y+9][z+9];}
int rev(int i){return i/N*N+122-i%N;}
bool twin;
long double cov(int i){return i<N?5.L/(5*M[i].K+9):i>=3*N?.002L:twin?.001L:.002L;}
long double d0(int i){return (1000-M[i].Q)/1000.L;}long double d(int i){return (10000-(10*M[i].K+17))/10000.L;}
struct Mom{long double v=0,ab=0;};unordered_map<U,Mom> raw,Wick[6];long long rc=0,ec=0,wc=0;
U pack(int*t,int n){sort(t,t+n);U u=0;for(int i=0;i<n;i++)u=(u<<9)|t[i];return u;}
void unpack(U k,int*t,int n){for(int i=n-1;i>=0;i--){t[i]=k&511;k>>=9;}}
using Tri=array<int,3>;vector<Tri>C[N];
void add(int*t,long double c,long double ab){if(!ab)return;int u[5],r[5];copy(t,t+5,u);for(int j=0;j<5;j++)r[j]=rev(t[j]);for(int i=0;i<2;i++){U k=pack(i?r:u,5);auto &z=raw[k];z.v+=c/2;z.ab+=ab/2;rc++;}}
// derivative scalar of quartic piece at ref inner y=d0 X+ξ.
// abstract idx≥2N is inner ξ.
struct Term{array<int,3> t;long double c,ab;};
vector<Term> grad[N];
void mkgrad(int k){if(!grad[k].empty())return;unordered_map<U,Mom>A;
 for(auto t:C[k]){
  // x_i Δ_j Δ_l /4; Δ_iΔ_jΔ_l /6; −h/12*(Q_k+Q_i+Q_j+Q_l)* y_i y_j y_l
  for(int type=0;type<3;type++)for(int mask=0;mask<8;mask++){
   if(type==0&&(mask&1))continue;
   long double c=type==0?.25L:type==1?1.L/6:-(M[k].Q+M[t[0]].Q+M[t[1]].Q+M[t[2]].Q)/12000.L;
   int u[3];for(int j=0;j<3;j++){bool noise=(mask>>j)&1;u[j]=t[j]+(noise?2*N:0);
    if(!noise&&!(type==0&&j==0))c*=type==2?d0(t[j]):-M[t[j]].Q/1000.L;}
   auto &z=A[pack(u,3)];z.v+=c;z.ab+=abs(c);
  }
 }
 // retain absolute accumulation mass separately for robust coefficient cancellation.
 for(auto [key,z]:A){int u[3];unpack(key,u,3);grad[k].push_back({{u[0],u[1],u[2]},z.v,z.ab});}
}
void legs(int p,int q,int r,long double c){
 long double A=1-d0(p)*d0(q),B=1-d0(r);
 for(int j=0;j<2;j++){int k=j?q:p,o=j?p:q;mkgrad(k);for(auto z:grad[k])for(int f=0;f<2;f++){
  int t[]={z.t[0],z.t[1],z.t[2],o+2*N*f,r+N};add(t,c*B*z.c*.002L*(f?.5L:d0(o)),abs(c*B)*z.ab*.002L*(f?.5L:d0(o)));
 }}
 mkgrad(r);for(auto z:grad[r]){int t[]={z.t[0],z.t[1],z.t[2],p+N,q+N};add(t,-c*A*z.c*.002L,abs(c*A)*z.ab*.002L);}
}
void wick(int*t,int i,int used,int*L,int l,long double v,long double ab){
 if(i==5){int x[5];copy(L,L+l,x);auto &m=Wick[l][pack(x,l)];m.v+=v;m.ab+=ab;wc++;return;}
 if(used&(1<<i)){wick(t,i+1,used,L,l,v,ab);return;}
 L[l]=t[i];wick(t,i+1,used,L,l+1,v,ab);
 for(int j=i+1;j<5;j++)if(!(used&(1<<j))&&rev(t[i])==t[j])wick(t,i+1,used|(1<<j),L,l,v*cov(t[i]),ab*cov(t[i]));
}
void expand(int*t,int*iout,int n,long double v,long double ab){
 if(n==5){int L[5];wick(iout,0,0,L,0,v,ab);ec++;return;}
 int k=t[n]%N,block=t[n]/N;
 if(block==2){iout[n]=k+3*N;expand(t,iout,n+1,v,ab);return;}
 if(!twin&&!block){iout[n]=k;expand(t,iout,n+1,v,ab);return;}
 iout[n]=k;expand(t,iout,n+1,v*d0(k),ab*d0(k));
 iout[n]=k+N;expand(t,iout,n+1,v,ab);
 if(twin){iout[n]=k+2*N;expand(t,iout,n+1,v*(block?1:-1),ab);}
}
int main(int argc,char**argv){
 assert(argc==3);twin=string(argv[1])=="twin";string weight=argv[2];
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST&&numeric_limits<long double>::is_iec559);
 ifstream in("MH_LOCAL5_MODES.txt");int n;in>>n;assert(n==N);fill(&ID[0][0][0],&ID[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){int z;in>>M[i].x>>M[i].y>>M[i].z>>M[i].K>>z;M[i].Q=M[i].K+1;ID[M[i].x+9][M[i].y+9][M[i].z+9]=i;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++){auto p=M[i],q=M[j],r=M[k];int z=find(p.x+q.x+r.x,p.y+q.y+r.y,p.z+q.z+r.z);if(z>=0)C[z].push_back({i,j,k});}
 long double cc[3]={-32214523903207487.L/100000000000000000.L,55769820959041455.L/1000000000000000000.L,-9450461216465383.L/10000000000000000.L};
 int cam[3][3]={{1,0,0},{1,1,0},{-2,-1,0}};int per[3]={0,1,2};
 do{for(int s=0;s<8;s++){int cam0[3];for(int l=0;l<3;l++){int v[3];for(int k=0;k<3;k++)v[k]=((s>>k)&1?-1:1)*cam[l][per[k]];cam0[l]=find(v[0],v[1],v[2]);}
 for(int l=0;l<3;l++){int p=cam0[(l+1)%3],q=cam0[(l+2)%3],r=cam0[l];long double c=cc[l]/48;if(weight=="outer")c*=d(p)*d(q)+d(r);legs(p,q,r,c);}
 }}while(next_permutation(per,per+3));
 cerr<<"raw count "<<raw.size()<<" "<<rc<<endl;
 for(auto[k,z]:raw){int t[5],o[5];unpack(k,t,5);expand(t,o,0,z.v,z.ab);}
 cerr<<"expanded "<<ec<<" Wick calls "<<wc<<" sizes "<<Wick[1].size()<<" "<<Wick[3].size()<<" "<<Wick[5].size()<<endl;
 assert(wc<1000000000LL&&ec<1000000000LL&&rc<1000000000LL);
 long double norms[6][6][6][6]={};
 for(int l=0;l<=5;l++)for(auto[k,z]:Wick[l]){int t[5],ct[4]={};unpack(k,t,l);long double v=1;int old=-1,m=0;for(int j=0;j<l;j++){ct[t[j]/N]++;m=t[j]==old?m+1:1;old=t[j];v*=m*cov(old);}
 long double a=abs(z.v)+1e-8L*z.ab;norms[ct[0]][ct[1]][ct[2]][ct[3]]+=a*a*v*(1+1e-8L);}
 cout<<setprecision(19)<<"{\"twin\":"<<(twin?"true":"false")<<",\"weight\":\""<<weight<<"\",\"raw_count\":"<<raw.size()<<",\"raw_calls\":"<<rc<<",\"expanded_calls\":"<<ec<<",\"wick_calls\":"<<wc<<",\"norms\":[";
 bool start=true;for(int d=0;d<=5;d++)for(int h=0;h<=5;h++)for(int j=0;j<=5;j++)for(int k=0;k<=5;k++)if(norms[d][h][j][k]>0){if(!start)cout<<",";start=false;cout<<"{\"d\":"<<d<<",\"H\":"<<h<<",\"W\":"<<j<<",\"U\":"<<k<<",\"norm2_upper\":"<<nextafter((double)(norms[d][h][j][k]*(1+1e-8L)),numeric_limits<double>::infinity())<<"}";}
 cout<<"]}"<<endl;
}
