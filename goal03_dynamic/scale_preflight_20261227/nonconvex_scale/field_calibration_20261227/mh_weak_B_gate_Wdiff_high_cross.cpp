#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <unordered_map>
#include <vector>
using namespace std;using Key=uint64_t;
constexpr int N=123; struct Mode{int x,y,z,K,Q;bool vis;};
vector<Mode> modes;int ix[19][19][19];
using Triple=array<int,3>;vector<Triple> conv[N];
struct Moment{long double val=0,ab=0;};
unordered_map<Key,Moment> raw,wick3,wick1;
int rev(int i){return i/123*123+122-i%123;}
long double var(int i){return i<N?5.L/(5*modes[i].K+9):1.L/500;}
Key pack(int *t,int n){sort(t,t+n);Key q=0;for(int j=0;j<n;j++)q=(q<<9)|t[j];return q;}
void unpack(Key k,int *t,int n){for(int j=n-1;j>=0;j--){t[j]=k&511;k>>=9;}}
void add(int a,int b,Triple t,long double v){int ids[5]={a,b,t[0],t[1],t[2]};Key k=pack(ids,5);auto &q=raw[k];q.val+=v;q.ab+=abs(v);}
void wick_rec(int *t,int idx,int used,int *left,int m,long double co,long double ab){
 if(idx==5){if(m==5)return;int ids[5];copy(left,left+m,ids);auto &dict=m==3?wick3:wick1;auto &v=dict[pack(ids,m)];v.val+=co;v.ab+=ab;return;}
 if(used&(1<<idx)){wick_rec(t,idx+1,used,left,m,co,ab);return;}
 left[m]=t[idx];wick_rec(t,idx+1,used,left,m+1,co,ab);
 for(int j=idx+1;j<5;j++)if(!(used&(1<<j))&&rev(t[idx])==t[j])wick_rec(t,idx+1,used|(1<<j),left,m,co*var(t[idx]),ab*var(t[idx]));
}
long double sq[6][6]{},ups[6][6]{};long long ct[6][6]{};
void normadd(Key k,int d,Moment q){
 int t[5];unpack(k,t,d);int src=0,prev=-1,m=0;long double factor=1;
 for(int j=0;j<d;j++){src+=t[j]<N;m=(t[j]==prev?m+1:1);factor*=m*var(t[j]);prev=t[j];}
 int o=d-src;sq[src][o]+=q.val*q.val*factor;long double upper=abs(q.val)+1e-8L*q.ab;ups[src][o]+=upper*upper*factor*(1+1e-8L);ct[src][o]++;
}

struct PP {int d;array<int,3> t;long double c,a;};
struct WW {int d;array<int,5> t;long double c,a;};
void cross_low(){
 ifstream in("MH_QUINTIC_B1_PLOW.txt");int n;in>>n;vector<PP> pls(n);vector<uint32_t> index[N];
 for(int i=0;i<n;i++){auto &p=pls[i];in>>p.d>>p.t[0]>>p.t[1]>>p.t[2]>>p.c>>p.a;int prev=-1;for(int j=0;j<p.d;j++)if(p.t[j]<N&&p.t[j]!=prev){index[p.t[j]].push_back(i);prev=p.t[j];}}
 map<int,vector<WW>> groups;
 for(auto [k,v]:raw){int t[5];unpack(k,t,5);WW w;w.d=0;w.c=v.val;w.a=v.ab;int noise=-1;for(int i=0;i<5;i++)if(t[i]<N)w.t[w.d++]=t[i];else{assert(noise==-1);noise=t[i]-N;}groups[noise].push_back(w);}
 long double total[9]{},upper[9]{};long long calls[9]{},coeff[9]{},maxg=0;
 for(auto &[g,ws]:groups){
  int ng=g<0?0:1;
  vector<unordered_map<Key,Moment>> sums(9);
  for(auto &w:ws){
   for(int mask=1;mask<(1<<w.d);mask++){
    int ns=__builtin_popcount((unsigned)mask);if(ns>3)continue;int sel[3],nr=0,remain[5],na=0;long double wf=w.c,wa=w.a;
    for(int j=0;j<w.d;j++)if(mask&(1<<j)){sel[nr++]=rev(w.t[j]);wf*=var(w.t[j]);wa*=var(w.t[j]);}else remain[na++]=w.t[j];
    sort(sel,sel+nr,[&](int u,int v){return index[u].size()<index[v].size();});
    for(uint32_t k:index[sel[0]]){
     auto &p=pls[k];if(p.d<ns)continue;int used=0,ways=1;bool ok=true;
     for(int j=0;j<ns;j++){int count=0,pos=-1;for(int a=0;a<p.d;a++)if(!(used&(1<<a))&&p.t[a]==sel[j]){count++;if(pos<0)pos=a;}
      if(!count){ok=false;break;}ways*=count;used|=1<<pos;}
     if(!ok)continue;
     int ids[8],m=0;for(int a=0;a<na;a++)ids[m++]=remain[a];for(int a=0;a<p.d;a++)if(!(used&(1<<a)))ids[m++]=p.t[a];
     int degree=m+ng;assert(degree<=6);auto &v=sums[degree][pack(ids,m)];v.val+=wf*p.c*ways;v.ab+=wa*p.a*ways;calls[degree]++;
    }
   }
  }
  for(int d=0;d<=6;d++){int m=d-ng;if(m<0)continue;coeff[d]+=sums[d].size();maxg=max(maxg,(long long)sums[d].size());
   for(auto [k,v]:sums[d]){int t[8];unpack(k,t,m);long double norm=ng?1.L/500:1.L;int prev=-1,mult=0;for(int j=0;j<m;j++){mult=t[j]==prev?mult+1:1;norm*=var(t[j])*mult;prev=t[j];}
   total[d]+=v.val*v.val*norm;long double up=abs(v.val)+1e-6L*v.ab;upper[d]+=up*up*norm*(1+1e-6L);}
  }
 }
 cout<<setprecision(18)<<"{\"scope\":\"W mean-shift degree5 x reference low-chaos nonzero contractions, guarded numerical\",\"groups\":"<<groups.size()<<",\"max_group\":"<<maxg<<",\"rows\":[";
 bool first=true;for(int j=0;j<=6;j++)if(calls[j]){if(!first)cout<<",";first=false;cout<<"{\"degree\":"<<j<<",\"calls\":"<<calls[j]<<",\"coefficients\":"<<coeff[j]<<",\"variance\":"<<(double)total[j]<<",\"guarded_display\":"<<(double)upper[j]<<"}";}cout<<"]}\n";
}

int main(){
 ifstream f("MH_LOCAL5_MODES.txt");int n;f>>n;assert(n==N);fill(&ix[0][0][0],&ix[0][0][0]+19*19*19,-1);
 for(int i=0;i<N;i++){Mode m;int v;f>>m.x>>m.y>>m.z>>m.K>>v;m.Q=m.K+1;m.vis=v;modes.push_back(m);ix[m.x+9][m.y+9][m.z+9]=i;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int l=0;l<N;l++){auto a=modes[i],b=modes[j],c=modes[l];int k=ix[a.x+b.x+c.x+9][a.y+b.y+c.y+9][a.z+b.z+c.z+9];if(k>=0&&modes[k].vis)conv[k].push_back({i,j,l});}
 ifstream ff("MH_LOCAL5_W_TRI.txt");ff>>n;long long calls=0;
 for(int i=0;i<n;i++){int p,q,r;long double c;ff>>p>>q>>r>>c;c/=6000.L;
  for(auto t:conv[r]){add(p,q,t,-c);calls++;}
  for(auto t:conv[p]){add(r,q,t,c*(1000-modes[q].Q)/1000);add(r,q+N,t,c);calls+=2;}
  for(auto t:conv[q]){add(r,p,t,c*(1000-modes[p].Q)/1000);add(r,p+N,t,c);calls+=2;}
 }
 cerr<<"calls "<<calls<<" raw "<<raw.size()<<endl;cross_low();return 0;
 for(auto [k,v]:raw){int t[5],l[5];unpack(k,t,5);normadd(k,5,v);wick_rec(t,0,0,l,0,v.val,v.ab);}
 ofstream low("MH_WEAK_B_GATE_WDIFF_LOW.txt");low<<setprecision(numeric_limits<long double>::max_digits10);for(auto [k,v]:wick3){normadd(k,3,v);low<<3<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}for(auto [k,v]:wick1){normadd(k,1,v);low<<1<<" "<<k<<" "<<v.val<<" "<<v.ab<<"\n";}
 cout<<setprecision(18)<<"{\"scope\":\"linear mean correction to W, degree5 only; exact Wick combinatorics, guarded diagnostic\",\"raw_calls\":"<<calls<<",\"raw_distinct\":"<<raw.size()<<",\"rows\":[";
 bool first=true;for(int i=0;i<6;i++)for(int j=0;j<6-i;j++)if(ct[i][j]){if(!first)cout<<",";first=false;cout<<"\n{\"source\":"<<i<<",\"noise\":"<<j<<",\"count\":"<<ct[i][j]<<",\"variance\":"<<(double)sq[i][j]<<",\"guarded_display\":"<<(double)ups[i][j]<<"}";}cout<<"]}\n";
}
