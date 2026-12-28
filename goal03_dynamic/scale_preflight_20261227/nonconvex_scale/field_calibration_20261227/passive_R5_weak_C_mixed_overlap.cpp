#include <bits/stdc++.h>
using namespace std;using ld=long double;using U=uint64_t;
struct Q{int x=0,y=0,z=0;Q operator+(Q b)const{return{x+b.x,y+b.y,z+b.z};}Q operator-(Q b)const{return{x-b.x,y-b.y,z-b.z};}Q operator-()const{return{-x,-y,-z};}};
int enc(Q a){return ((a.x+64)*256+a.y+64)*256+a.z+64;}
Q dec(int t){return {t/(256*256)-64,(t/256)%256-64,t%256-64};}
long long fact(int n){long long a=1;while(n>1)a*=n--;return a;}
long long comb(int n,int k){if(k<0||k>n)return 0;return fact(n)/fact(k)/fact(n-k);}
struct V{ld s=0,m=0;};struct Term{vector<int> t;ld f;};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);static_assert(numeric_limits<ld>::digits>=64);
 int N,R,n,G1,G2,T1,T2;if(!(cin>>N>>R>>n>>G1>>G2>>T1>>T2))return 2;
 int k1=n-G1,k2=n-G2;vector<Q>w(N);vector<ld>s(N);unordered_map<int,int> idx;
 for(int i=0;i<N;i++){cin>>w[i].x>>w[i].y>>w[i].z>>s[i];idx[enc(w[i])]=i;if(!(s[i]>0&&isfinite(s[i])))return 3;}
 vector<Term>A(T1),B(T2);for(auto&t:A){t.t.resize(k1);for(int&i:t.t)cin>>i;cin>>t.f;}for(auto&t:B){t.t.resize(k2);for(int&i:t.t)cin>>i;cin>>t.f;}
 int H=4*R+1,sh=2*R;auto ci=[&](Q q){return((q.x+sh)*H+q.y+sh)*H+q.z+sh;};auto inside=[&](Q q){return max({abs(q.x),abs(q.y),abs(q.z)})<=sh;};vector<ld> pair(H*H*H);for(int i=0;i<N;i++)for(int j=0;j<N;j++)pair[ci(w[i]+w[j])]+=s[i]*s[j];
 unordered_map<int,ld> cache;
 auto conv=[&](int g,Q p)->ld{if(g==0)return p.x==0&&p.y==0&&p.z==0;if(g==1){if(max({abs(p.x),abs(p.y),abs(p.z)})>R)return 0;auto i=idx.find(enc(p));return i==idx.end()?0:s[i->second];}if(g==2)return inside(p)?pair[ci(p)]:0;auto i=cache.find(enc(p));if(i!=cache.end())return i->second;ld z=0;for(int k=0;k<N;k++){Q q=p-w[k];if(inside(q))z+=s[k]*pair[ci(q)];}return cache[enc(p)]=z;};
 auto mult=[](vector<int>const&t)->ld{long long a=fact(t.size());int c=1;for(int i=1;i<=int(t.size());i++)if(i<int(t.size())&&t[i]==t[i-1])c++;else{a/=fact(c);c=1;}return a;};
 auto S=[&](vector<int>const&t){ld a=1;for(int i:t)a*=s[i];return a;};
 auto Qm=[&](vector<int>const&t){Q z;for(int i:t)z=z+w[i];return z;};
 auto pack=[](vector<int>const&t)->U{U z=0;for(int i:t)z=(z<<10)|i;return z;};
 auto unpack=[](U z,int k){vector<int>t(k);for(int i=k-1;i>=0;i--){t[i]=z&1023;z>>=10;}return t;};
 unsigned long long ops=0;using Map=unordered_map<U,unordered_map<int,V>>;
 auto make=[&](vector<Term>const&X,int k,int j){Map blocks;for(auto&t:X){set<U>seen;for(int mask=0;mask<(1<<k);mask++)if(__builtin_popcount((unsigned)mask)==j){vector<int>a,b;for(int i=0;i<k;i++)(mask&(1<<i)?a:b).push_back(t.t[i]);if(!seen.insert(pack(a)).second)continue;ld val=t.f*mult(a)*S(a);auto &v=blocks[pack(b)][enc(Qm(a))];v.s+=val;v.m+=abs(val);ops+=100;}}return blocks;};
 ld total=0,mass=0;cout<<setprecision(24);
 for(int t=max(0,G1+G2-n);t<=min(G1,G2);t++){int j1=G2-t,j2=G1-t,kU=n-G1-G2+t;if(kU>6)return 4;
  auto X=make(A,k1,j1),Y=make(B,k2,j2);ld val=0,ab=0;size_t shared=0;
  for(auto &p:X){auto z=Y.find(p.first);if(z==Y.end())continue;shared++;auto U0=unpack(p.first,kU);Q sh0=-Qm(U0);ld wt=mult(U0)*S(U0);auto&H=p.second;auto&J=z->second;ld v=0,a=0;
   if(t==0){for(auto &h:H){auto j=J.find(enc(sh0-dec(h.first)));if(j!=J.end()){v+=h.second.s*j->second.s;a+=h.second.m*j->second.m;ops+=10;}}}
   else for(auto &h:H){Q w=sh0-dec(h.first);for(auto &j:J){ld f=conv(t,w-dec(j.first));v+=h.second.s*j.second.s*f;a+=h.second.m*j.second.m*f;ops+=12;}}
   val+=wt*v;ab+=wt*a;
  }
  ld c=ld(comb(G1,t))*comb(k1,G2-t)/comb(n,G2);total+=c*val;mass+=c*ab;cout<<t<<" "<<val<<" "<<ab<<" "<<shared<<"\n";
 }
 if(!isfinite(total)||!isfinite(mass)||ops>=10000000000ULL)return 5;
 ld z=fact(n)*total,e=fact(n)*mass*1e-6L;cout<<"FINAL "<<nextafterl(z-e,-numeric_limits<ld>::infinity())<<" "<<nextafterl(z+e,numeric_limits<ld>::infinity())<<" "<<mass<<" "<<ops<<"\n";
}
