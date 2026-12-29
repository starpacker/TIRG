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
 int a[10]={},n=0;
 inline U key(int &stab) const{
 if(n==0){stab=48;return 0;}
 U choices=0;int best=128;
 for(int j=0;j<n;j++){int x=a[j];if(toMin[x]<best){best=toMin[x];choices=0;} if(toMin[x]==best)choices|=mask[x];}
 U mn=~U(0);stab=0;
 while(choices){int l=__builtin_ctzll(choices);choices&=choices-1;
 int b[10];for(int j=0;j<n;j++){int y=tr[a[j]][l],k=j;while(k&&b[k-1]>y){b[k]=b[k-1];--k;}b[k]=y;}
 U w=0;assert(n<=10);
 // For a neutral decuple the first nine sorted legs determine the tenth.
 for(int j=0;j<min(n,9);j++)w=(w<<7)+(b[j]+1);
 if(n==10)w|=U(1)<<63;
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

void gen(int id,const Word &w){
 int n=w.n;
 unordered_map<U,pair<I,int>,Hasher>col;
 for(int i=0;i<n;i++){
 int p=w.a[i];if((i&&p==w.a[i-1]))continue;
 int mult=count(w.a,w.a+n,p);
 col[w.plain()].first-=LL(mult)*q[p]*(scale/500);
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

 if(out.n>=9){
    assert((z>>56)!=0);
    assert(r==0&&d>=2&&coeff%(scale/1500)==0);
    auto& entry=col[z];entry.first+=mult*t.perm*(coeff/(scale/1500));
 }else{
 I val=I(coeff)*num*t.perm*(fac[d]/fac[m])/den;
 assert(-I(LLONG_MAX)/2<val&&val<I(LLONG_MAX)/2);
 auto&item=col[z];item.first+=LL(val);item.second+=(d<=1?mult+1:r>0?1:0);
 }
 }
 }
 }
 }

 for(auto&[j,c]:col){
    if(j>>56){
        assert(c.second==0 && c.first<2147483647&&c.first>-2147483647);
        int val=c.first;
        fH.write((char*)&j,8);fH.write((char*)&id,4);fH.write((char*)&val,4);
    }else{
        assert(c.first<LLONG_MAX&&c.first>LLONG_MIN);LL value=c.first;fL.write((char*)&j,8);fL.write((char*)&value,8);fL.write((char*)&id,4);fL.write((char*)&c.second,4);
    }
 }
}
int main(){
 ifstream("constants")>>D0>>D1;assert(D0&&D1);setup();
 ifstream in("acols",ios::binary);U key;
 fL.open("AL",ios::binary);fH.open("AH",ios::binary);
 int id=0;
 while(in.read((char*)&key,sizeof(U))){
    Word w;
    while(key){w.a[w.n++]=int(key&127)-1;key>>=7;}
    reverse(w.a,w.a+w.n);

    assert(w.n==2||w.n==4||w.n==6||w.n==8);

    gen(id++,w);
 }
}
