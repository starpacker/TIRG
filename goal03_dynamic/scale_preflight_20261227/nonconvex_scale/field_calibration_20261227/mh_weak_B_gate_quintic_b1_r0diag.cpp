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
unordered_map<Key,long double> diag[6][6][4];
long double sums[6][6]{};long double upp[6][6]{};long long counts[6][6]{};
void add_moment(Key k,int degree,long double coef,long double ab){
 if(coef==0&&ab==0)return;int t[5];unpack(k,t,degree);
 int common=0;long double norm=1;int m=0,prev=-1;
 for(int i=0;i<degree;i++){int a=t[i];common+=(a<123&&modes[a].vis);m=(a==prev?m+1:1);norm*=var(a)*m;prev=a;}
 int other=degree-common;assert(isfinite(coef)&&isfinite(ab)&&isfinite(norm)&&norm>1e-100L);long double v=coef*coef*norm;assert(v==0||v>1e-200L);
 if(degree==5){int ct[5],m=0;for(int j=0;j<degree;j++)if(t[j]<N&&modes[t[j]].vis)ct[m++]=t[j];
  long double mass=(abs(coef)+1e-8L*ab);mass=mass*mass*norm*(1+1e-8L);
  for(int mask=1;mask<(1<<m);mask++){int r=__builtin_popcount((unsigned)mask);if(r>3)continue;int a[3],j=0;for(int k=0;k<m;k++)if(mask&(1<<k))a[j++]=ct[k];diag[common][other][r][pack(a,r)]+=mass;}
 }
 sums[common][other]+=v;
 // long double for diagnostic only; conservative interval guard of roundoff
 // will follow separately if this comparison is viable.
 upp[common][other]+=((abs(coef)+1e-8L*ab)*(abs(coef)+1e-8L*ab))*norm*(1+1e-8L);
 counts[common][other]++;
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
 long long nonzero=0;for(auto [key,n]:raw){if(!n)continue;nonzero++;
  int t[5],l[5],r[5];unpack(key,t,5);for(int j=0;j<5;j++)r[j]=rev(t[j]);auto it=raw.find(pack(r,5));assert(it!=raw.end()&&it->second==n);long double c=(long double)n/den;
  add_moment(key,5,c,abs(c));wick_rec(t,5,0,0,l,0,c);
 }
 cerr<<"nonzero "<<nonzero<<" degree3 "<<wick3.size()<<" degree1 "<<wick1.size()<<endl;
 ofstream low("MH_WEAK_B_GATE_B1_R0_LOW.txt");low<<setprecision(numeric_limits<long double>::max_digits10);
 for(auto [k,v]:wick3){add_moment(k,3,v.val,v.ab);low<<3<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}
 for(auto [k,v]:wick1){add_moment(k,1,v.val,v.ab);low<<1<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}
 assert(calls<50000000);ofstream dg("MH_WEAK_B_GATE_B1_R0_DIAG.txt");dg<<setprecision(numeric_limits<long double>::max_digits10);
 for(int e=0;e<6;e++)for(int H=0;H<6-e;H++)for(int r=1;r<=3;r++)for(auto [k,v]:diag[e][H][r])dg<<e<<" "<<H<<" "<<r<<" "<<k<<" "<<v<<"\n";
 cout<<setprecision(18)<<"{\n\"raw_calls\":"<<calls<<",\"raw_distinct\":"<<raw.size()<<",\"nonzero\":"<<nonzero<<",\"degree3\":"<<wick3.size()<<",\"degree1\":"<<wick1.size()<<",\"rows\":[";
 bool first=true;for(int i=0;i<=5;i++)for(int j=0;j<=5-i;j++)if(counts[i][j]){if(!first)cout<<",";first=false;cout<<"\n{\"common\":"<<i<<",\"other\":"<<j<<",\"count\":"<<counts[i][j]<<",\"variance\":"<<(double)sums[i][j]<<",\"guarded_display\":"<<nextafter((double)(upp[i][j]*(1+1e-8L)),numeric_limits<double>::infinity())<<"}";}
 cout<<"\n]}\n";
}
