#include <cstdint>
#include <array>
#include <vector>
#include <algorithm>
#include <fstream>
#include <map>
#include <unordered_map>
#include <iostream>
#include <climits>
#include <cassert>
#include <ctime>
using namespace std;
using I=__int128_t; using U=uint64_t; using LL=int64_t;
const LL scale=300000000000000LL;
using V=array<int,3>;
int dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V operator+(V a,V b){for(int i=0;i<3;i++)a[i]+=b[i];return a;}
V operator-(V a){for(int&i:a)i=-i;return a;}
V modes[123];int q[123],tr[123][48],toMin[123];U mask[123];map<V,int>indexof;
struct listT{int a[3]={},perm=1;};
map<V,vector<listT>> T[4];
int fac[]={1,1,2,6,24,120,720,5040,40320};
void setup(){
 int N=0;
 for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
 V k{x,y,z};int s=dot(k,k); if(s>9)continue;
 modes[N]=k;q[N]=4500*s+1250;indexof[k]=N++;}assert(N==123);
 for(int j=0;j<N;j++){
 int h=0;V v{0,1,2}; toMin[j]=123;
 do{for(int s=0;s<8;s++){
 V k;for(int i=0;i<3;i++)k[i]=(1-2*(s>>i&1))*modes[j][v[i]];
 int t=indexof.at(k);tr[j][h]=t;
 if(t<toMin[j]){mask[j]=0;toMin[j]=t;}
 if(t==toMin[j])mask[j]|=U(1)<<h;
 h++;
 }}while(next_permutation(v.begin(),v.end()));
 }
 T[0][V{}].push_back({});
 for(int i=0;i<N;i++){
 T[1][modes[i]].push_back({{i},1});
 for(int j=i;j<N;j++){
 T[2][modes[i]+modes[j]].push_back({{i,j},(i==j?1:2)});
 for(int k=j;k<N;k++)T[3][modes[i]+modes[j]+modes[k]].push_back({{i,j,k},i==k?1:i==j||j==k?3:6});}}
}
struct Word{
 int a[9]={},n=0;
 inline U key(int &stab) const{
 if(n==0){stab=48;return 0;}
 U choices=0;int best=128;
 for(int j=0;j<n;j++){int x=a[j];if(toMin[x]<best){best=toMin[x];choices=0;} if(toMin[x]==best)choices|=mask[x];}
 U mn=~U(0);stab=0;
 while(choices){int l=__builtin_ctzll(choices);choices&=choices-1;
 int b[9];for(int j=0;j<n;j++){int y=tr[a[j]][l],k=j;while(k&&b[k-1]>y){b[k]=b[k-1];--k;}b[k]=y;}
 U w=0;for(int j=0;j<n;j++)w=(w<<7)+(b[j]+1);
 if(w<mn){mn=w;stab=1;}else if(mn==w)stab++;
 }
 return mn;
 }
 inline U plain()const{U v=0;for(int j=0;j<n;j++)v=(v<<7)+(a[j]+1);return v;}
};
struct Packed{U w;int mass,lam;double norm;};
Packed describe(const Word &w,U id,int stab){
 int p=stab,l=0;double s=1./48;
 for(int j=0;j<w.n;j++){int same=1;for(int k=0;k<j;k++)same+=(w.a[j]==w.a[k]);p*=same;s*=500./q[w.a[j]];l+=q[w.a[j]];}
 return {id,p,l,s*p};
}
struct Low{int row,col;LL val;int times,pad=0;};struct High{int row,col,val;};
vector<Word>base;vector<Packed>lo,hi;
struct Hasher{size_t operator()(U u)const{u^=u>>24;u*=0x9e3779b97f4a7c15ull;return u^(u>>32);}};
unordered_map<U,int,Hasher>indexL,indexH;
void basis(Word&w,int start,int d,V v){
 if(d==1){
 auto it=indexof.find(-v);if(it==indexof.end()||it->second<start)return;
 w.a[w.n++]=it->second;int s;U z=w.key(s);if(w.plain()==z){indexL[z]=int(lo.size());base.push_back(w);lo.push_back(describe(w,z,s));}w.n--;return;}
 for(int i=start;i<123;i++){w.a[w.n++]=i;basis(w,i,d-1,v+modes[i]);w.n--;}
}
LL D0,D1;ofstream fL,fH;
void gen(int id,const Word &w,int only=-1){
 int n=w.n;map<int,pair<I,int>>col;unordered_map<int,int>hcol;
 for(int i=0;i<n;i++){
 int p=w.a[i];if((only>=0&&p!=only)||(i&&p==w.a[i-1]))continue;
 int mult=count(w.a,w.a+n,p);
 col[indexL.at(w.plain())].first-=LL(mult)*q[p]*(scale/500);
 Word rem;for(int j=0;j<n;j++)if(j!=i)rem.a[rem.n++]=w.a[j];
 for(int set=0;set<(1<<(n-1));set++){
 int r=__builtin_popcount(set);if(r>3)continue;
 Word a;V v=modes[p];int b[3],j0=0;I den=1,num=mult;
 for(int j=0;j<n-1;j++){int z=rem.a[j];if(set>>j&1){v=v+modes[z];den*=q[z];num*=500;b[j0++]=122-z;}else a.a[a.n++]=z;}
 for(int d=r;d<=3;d++){
 int m=d-r;auto it=T[m].find(v);if(it==T[m].end())continue;
 for(const auto&t:it->second){
 Word out=a;for(int j=0;j<m;j++){out.a[out.n++]=t.a[j];b[r+j]=t.a[j];}
 LL coeff=d==0?D0:d==1?D1:d==2?(-10500-4500*dot(modes[b[0]],modes[b[1]]))*(scale/500):-scale/6;
 int stab;U z=out.key(stab);
 if(out.n>5){
 assert(r==0&&d>=2&&coeff%(scale/1500)==0);
 auto [p0,inserted]=indexH.try_emplace(z,hi.size());if(inserted)hi.push_back(describe(out,z,stab));
 hcol[p0->second]+=mult*t.perm*(coeff/(scale/1500));
 }else{
 I val=I(coeff)*num*t.perm*(fac[d]/fac[m])/den;
 assert(-I(LLONG_MAX)/2<val&&val<I(LLONG_MAX)/2);
 auto&item=col[indexL.at(z)];item.first+=LL(val);item.second+=(d<=1?mult+1:r>0?1:0);
 }
 }
 }
 }
 }
 for(auto&[j,c]:col){assert(c.first<LLONG_MAX&&c.first>LLONG_MIN);Low row{j,id,LL(c.first),c.second};fL.write((char*)&row,sizeof row);}
 for(auto&[j,c]:hcol)if(c){High row{j,id,c};fH.write((char*)&row,sizeof row);}
}
int main(){
 ifstream("constants")>>D0>>D1;assert(D0&&D1);
 setup();Word w;lo.push_back({0,48,0,1});base.push_back(w);indexL[0]=0;
 for(int i=1;i<=5;i++){basis(w,0,i,V{});cerr<<i<<" "<<lo.size()<<endl;}
 assert(lo.size()==11593);
 ofstream("lo",ios::binary).write((char*)lo.data(),sizeof(Packed)*lo.size());
 fL.open("L",ios::binary);fH.open("H",ios::binary);indexH.reserve(3000000);hi.reserve(3000000);
 for(int i=1;i<(int)lo.size();i++){gen(i,base[i]);if(i%2000==0)cerr<<i<<" "<<hi.size()<<endl;}
 ofstream("hi",ios::binary).write((char*)hi.data(),sizeof(Packed)*hi.size());
 cerr<<hi.size()<<endl;
 return 0;
}
