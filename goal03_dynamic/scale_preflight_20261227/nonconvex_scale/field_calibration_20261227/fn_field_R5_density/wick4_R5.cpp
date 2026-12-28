#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using UU=__uint128_t;constexpr int n=21,N=9261;
U p;U mul(U a,U b){return U(UU(a)*b%p);}U add(U a,U b){U z=a+b;return z>=p?z-p:z;}
U powm(U a,U b){U q=1;for(;b;b>>=1,a=mul(a,a))if(b&1)q=mul(q,a);return q;}
int idx(int a,int b,int c){return (a*n+b)*n+c;}int mod(int a){a%=n;return a<0?a+n:a;}
array<int,3> coord(int i){return {i/(n*n),i/n%n,i%n};}
int opposite(int i){auto a=coord(i);return idx(mod(-a[0]),mod(-a[1]),mod(-a[2]));}
using V=vector<U>;U tw[2][21][21];
V dft(V a,bool inv){
 V b(N);for(int stride:{1,n,n*n}){
  for(int start=0;start<N;start++)if((start/stride)%n==0){
   for(int k=0;k<n;k++){UU v=0;for(int j=0;j<n;j++)v+=UU(a[start+j*stride])*tw[inv][k][j];b[start+k*stride]=U(v%p);}
  }
  a.swap(b);
 }
 if(inv){U x=powm(N,p-2);for(auto &z:a)z=mul(x,z);}return a;
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);int G,R;cin>>G>>R;vector<array<int,6>> graphs(G);for(auto &g:graphs)for(int &a:g)cin>>a;
 vector<array<int,4>> orbits;for(int a=0;a<=10;a++)for(int b=a;b<=10;b++)for(int c=b;c<=10;c++){
  array<int,3> z={a,b,c};set<int> used;do{for(int i:{-1,1})for(int j:{-1,1})for(int k:{-1,1})used.insert(idx(mod(i*z[0]),mod(j*z[1]),mod(k*z[2])));}while(next_permutation(z.begin(),z.end()));
  orbits.push_back({a,b,c,(int)used.size()});
 }
 int weight=0;for(auto r:orbits)weight+=r[3];assert(weight==N&&orbits.size()==286);
 int opp[N];for(int i=0;i<N;i++)opp[i]=opposite(i);
 vector<vector<int>> maps(orbits.size(),vector<int>(N));
 for(int r=0;r<(int)orbits.size();r++)for(int i=0;i<N;i++){auto a=coord(i);maps[r][i]=idx(mod(orbits[r][0]-a[0]),mod(orbits[r][1]-a[1]),mod(orbits[r][2]-a[2]));}
 int es[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
 for(int trial=0;trial<R;trial++){
  U root;cin>>p>>root;assert(p<(U(1)<<61)&&p%21==1&&root!=1&&powm(root,21)==1&&powm(root,3)!=1&&powm(root,7)!=1);
  for(int inv=0;inv<2;inv++)for(int k=0;k<n;k++)for(int j=0;j<n;j++)tw[inv][k][j]=powm(root,mod((inv?-1:1)*k*j));
  V sp(N);for(U &z:sp)cin>>z;
  V C=dft(sp,false);assert(dft(C,true)==sp);
  for(int i=0;i<N;i++)assert(C[i]==C[opp[i]]);
  vector<V> Cp(5,V(N,1)),S(5);for(int d=1;d<=4;d++)for(int i=0;i<N;i++)Cp[d][i]=mul(Cp[d-1][i],C[i]);
  for(int d=0;d<=4;d++)S[d]=dft(Cp[d],true);assert(S[1]==sp);
  map<pair<int,int>,V> FF;
  auto F=[&](int a,int b)->const V&{if(a>b)swap(a,b);auto k=make_pair(a,b);auto it=FF.find(k);if(it==FF.end()){V q(N);for(int i=0;i<N;i++)q[i]=mul(S[a][i],S[b][i]);it=FF.emplace(k,dft(q,false)).first;}return it->second;};
  U invN=powm(N,p-2),complete=0;bool have=false;
  vector<U> results;
  for(auto g:graphs){
   int a[4][4]{};for(int e=0;e<6;e++)a[es[e][0]][es[e][1]]=a[es[e][1]][es[e][0]]=g[e];
   int i=-1,j=-1;for(int u=0;u<4;u++)for(int v=u+1;v<4;v++)if(!a[u][v])i=u,j=v;
   U v=0;
   if(i>=0){int k=-1,l=-1;for(int u=0;u<4;u++)if(u!=i&&u!=j){if(k<0)k=u;else l=u;}
    const V &x=F(a[i][k],a[i][l]),&y=F(a[j][k],a[j][l]);
    for(int r=0;r<N;r++)v=add(v,mul(Cp[a[k][l]][r],mul(x[r],y[r])));v=mul(v,invN);
   }else{
    for(int u=0;u<4;u++){int deg=0;for(int vv=0;vv<4;vv++)deg+=a[u][vv];assert(deg==4);}
    for(int u=0;u<4;u++)for(int vv=u+1;vv<4;vv++)assert(a[u][vv]==1||a[u][vv]==2);
    if(!have){
     V ar(N);for(int r=0;r<(int)orbits.size();r++){
      for(int s=0;s<N;s++)ar[s]=mul(C[s],C[maps[r][s]]);
      V A=dft(ar,true);U inn=0;for(int k=0;k<N;k++)inn=add(inn,mul(S[2][k],mul(A[k],A[opp[k]])));
      int ri=idx(orbits[r][0],orbits[r][1],orbits[r][2]);complete=add(complete,mul(orbits[r][3],mul(Cp[2][ri],inn)));
     }complete=mul(complete,invN);have=true;
    }
    v=complete;
   }
   results.push_back(v);
  }
  cout<<p;for(U z:results)cout<<' '<<z;cout<<'\n';cout.flush();
 }
}
