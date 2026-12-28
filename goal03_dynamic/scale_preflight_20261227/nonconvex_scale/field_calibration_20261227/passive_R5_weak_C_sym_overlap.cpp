#include <bits/stdc++.h>
using namespace std;
using ld=long double;using U=uint64_t;
struct Q{int x=0,y=0,z=0;Q operator+(Q b)const{return {x+b.x,y+b.y,z+b.z};}Q operator-(Q b)const{return {x-b.x,y-b.y,z-b.z};}Q operator-()const{return {-x,-y,-z};}};
int enc(Q a){return ((a.x+32)*128+a.y+32)*128+a.z+32;}
Q dec(int t){return {t/(128*128)-32,(t/128)%128-32,t%128-32};}
long long fact(int n){long long a=1;while(n>1)a*=n--;return a;}
long long comb(int n,int k){return fact(n)/fact(k)/fact(n-k);}
struct V{ld s=0,m=0;};
struct Term{vector<int> t;ld f;};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 static_assert(numeric_limits<ld>::digits>=64);
 int N,R,k,G,T; if(!(cin>>N>>R>>k>>G>>T))return 2;
 vector<Q> w(N);vector<ld>s(N);unordered_map<int,int> idx;
 for(int i=0;i<N;i++){cin>>w[i].x>>w[i].y>>w[i].z>>s[i];idx[enc(w[i])]=i;if(!(s[i]>0&&isfinite(s[i])))return 3;}
 vector<Term> terms(T);for(auto &v:terms){v.t.resize(k);for(auto &x:v.t)cin>>x;cin>>v.f;if(!isfinite(v.f))return 4;}
 int B=4*R+1,sh=2*R;
 auto cidx=[&](Q q){return ((q.x+sh)*B+q.y+sh)*B+q.z+sh;};
 auto inside=[&](Q q){return max({abs(q.x),abs(q.y),abs(q.z)})<=sh;};
 vector<ld> pair(B*B*B,0);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)pair[cidx(w[i]+w[j])]+=s[i]*s[j];
 unordered_map<int,ld> triple;
 auto conv=[&](int g,Q p)->ld{
 if(g==0)return (p.x==0&&p.y==0&&p.z==0)?1:0;
 if(g==1){auto it=idx.find(enc(p));return it==idx.end()?0:s[it->second];}
 if(g==2)return inside(p)?pair[cidx(p)]:0;
 int t=enc(p);auto it=triple.find(t);if(it!=triple.end())return it->second;
 ld x=0;for(int i=0;i<N;i++){Q u=p-w[i];if(inside(u))x+=s[i]*pair[cidx(u)];}triple[t]=x;return x;
 };
 auto mult=[&](vector<int>const&t)->ld{long long a=fact(t.size());int n=1;for(int i=1;i<=int(t.size());i++){if(i<int(t.size())&&t[i]==t[i-1])n++;else{a/=fact(n);n=1;}}return a;};
 auto productS=[&](vector<int>const&t)->ld{ld a=1;for(int i:t)a*=s[i];return a;};
 auto mom=[&](vector<int>const&t)->Q{Q a;for(int i:t)a=a+w[i];return a;};
 auto pack=[](vector<int>const&t)->U{U a=0;for(int p:t)a=(a<<10)|(U)p;return a;};
 auto unpack=[](U z,int k){vector<int> t(k);for(int i=k-1;i>=0;i--){t[i]=z&1023;z>>=10;}return t;};
 ld total=0,mass=0;unsigned long long ops=0;
 cout<<setprecision(24);
 for(int j=0;j<=min(k,G);j++){
 ld val=0,ab=0;size_t groups=0;
 if(j==0){
 for(auto &t:terms){ld v=t.f*t.f*mult(t.t)*productS(t.t)*conv(G,-mom(t.t));val+=v;ab+=abs(v);ops+=100;}
 }else{
 unordered_map<U,unordered_map<int,V>> blocks;
 for(auto &t:terms){
 set<U> seen;
 for(int mask=0;mask<(1<<k);mask++)if(__builtin_popcount((unsigned)mask)==j){
 vector<int>A,T;for(int a=0;a<k;a++)(mask&(1<<a)?A:T).push_back(t.t[a]);
 U ar=pack(A);if(!seen.insert(ar).second)continue;
 auto &v=blocks[pack(T)][enc(mom(A))];ld z=t.f*mult(A)*productS(A);v.s+=z;v.m+=abs(z);ops+=100;
 }
 }
 groups=blocks.size();
 for(auto &block:blocks){
 auto T=unpack(block.first,k-j);Q sh0=-mom(T);ld wt=mult(T)*productS(T);auto &H=block.second;
 ld z=0,a=0;
 if(G==j){
 for(auto &p:H){auto q=H.find(enc(sh0-dec(p.first)));if(q!=H.end()){z+=p.second.s*q->second.s;a+=p.second.m*q->second.m;ops+=10;}}
 }else if(G-j==1 && H.size()>s.size()){
 // sparse covariance support, not all pairs
 for(auto &p:H){Q t=sh0-dec(p.first);for(int i=0;i<N;i++){auto q=H.find(enc(t-w[i]));if(q!=H.end()){z+=p.second.s*q->second.s*s[i];a+=p.second.m*q->second.m*s[i];ops+=12;}}}
 }else{
 for(auto &p:H){Q t=sh0-dec(p.first);for(auto &q:H){ld c=conv(G-j,t-dec(q.first));z+=p.second.s*q.second.s*c;a+=p.second.m*q.second.m*c;ops+=12;}}
 }
 val+=wt*z;ab+=wt*a;
 }
 }
 ld f=comb(G,j)*comb(k,j);total+=f*val;mass+=f*ab;
 cout<<j<<" "<<val<<" "<<ab<<" "<<groups<<"\n";
 }
 if(!isfinite(total)||!isfinite(mass)||ops>=10000000000ULL)return 5;
 ld guard=mass*1e-6L,upper=(total+guard)*fact(k+G)/comb(k+G,G);if(!(upper>=0))return 6;
 cout<<"FINAL "<<total<<" "<<mass<<" "<<ops<<" "<<nextafterl(upper,numeric_limits<ld>::infinity())<<"\n";
}
