#include<bits/stdc++.h>
#include<cfenv>
using namespace std;using Key=uint64_t;using XYZ=array<int,3>;struct Val{long double v=0,a=0;};
constexpr int N=515,L=61,sh=30,SZ=L*L*L;vector<XYZ>M;map<XYZ,int>idx;int K[N];long double s[N],m,r,u,g,ell;using Dict=unordered_map<Key,Val>;Dict raw[7];long long calls=0;
int neg(int k){return N-1-k;}Key pack(int*t,int n){sort(t,t+n);Key z=0;for(int i=0;i<n;i++)z=(z<<10)|t[i];return z;}void unpack(Key z,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=z&1023;z>>=10;}}
long double mass(int*t,int n){long double z=1;int prev=-1,c=0;for(int j=0;j<n;j++){c=t[j]==prev?c+1:1;prev=t[j];z*=c*s[t[j]];}return z;}
void add(Dict&d,int*t,int n,long double c){int w[6];copy(t,t+n,w);auto &v=d[pack(w,n)];v.v+=c;v.a+=abs(c);calls++;}
void order(int*t,int n,int j,int used,int*w,int d,long double c,Dict*P){
 if(j==n){add(P[d],w,d,c);return;}if(used>>j&1){order(t,n,j+1,used,w,d,c,P);return;}
 w[d]=t[j];order(t,n,j+1,used,w,d+1,c,P);for(int h=j+1;h<n;h++)if(!(used>>h&1)&&t[h]==neg(t[j]))order(t,n,j+1,used|(1<<h),w,d,c*s[t[j]],P);
}
void rawadd(Dict*P,initializer_list<int>t,long double c){int w[6],z[6];copy(t.begin(),t.end(),z);order(z,t.size(),0,0,w,0,c,P);}
int index(XYZ p){return ((p[0]+sh)*L+p[1]+sh)*L+p[2]+sh;}
XYZ decode(int k){return {k/(L*L)-sh,k/L%L-sh,k%L-sh};}
int fac(int n){int z=1;for(int j=2;j<=n;j++)z*=j;return z;}
int main(){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST);
 ifstream par("PARAM.txt");par>>m>>r>>u;int v=0;for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++)for(int k=-5;k<=5;k++)if(i*i+j*j+k*k<=25){M.push_back({i,j,k});idx[M.back()]=v;K[v]=9*(i*i+j*j+k*k);s[v]=1/(K[v]+m);v++;}assert(v==N);
 ell=m-r-u*accumulate(s,s+N,0.L)/2;int z0=N/2;
 long double cc[2][226]{},dd[2][226]{};for(int j=0;j<2;j++){ifstream f("A_MIX_ROOT"+to_string(j)+".txt");f>>g;int kk;while(f>>kk)f>>cc[j][kk]>>dd[j][kk];}
 vector<array<int,4>> tri[N];for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  XYZ p{};for(int j=0;j<3;j++)p[j]=M[a][j]+M[b][j]+M[c][j];auto it=idx.find(p);if(it!=idx.end())tri[it->second].push_back({a,b,c,(a==c?1:(a==b||b==c?3:6))});
 }
 auto A=[&](int p,int q,int l){return 2*g*(K[q]-K[p])/(K[p]+K[q]+K[l]+3*m);};
 vector<pair<XYZ,XYZ>> rot;XYZ perm={0,1,2};do{for(int i:{-1,1})for(int j:{-1,1})for(int k:{-1,1})rot.push_back({perm,{i,j,k}});}while(next_permutation(perm.begin(),perm.end()));
 auto R=[&](XYZ p,pair<XYZ,XYZ> q){return XYZ({p[q.first[0]]*q.second[0],p[q.first[1]]*q.second[1],p[q.first[2]]*q.second[2]});};
 vector<vector<vector<long double>>> all(2,vector<vector<long double>>(28,vector<long double>(SZ)));long double total[2][7]{};
 for(XYZ pp:vector<XYZ>{{1,0,0},{1,1,0},{2,1,0}}){
  int p=idx.at(pp);Dict high[7];set<XYZ> orbit;for(auto q:rot)orbit.insert(R(pp,q));int mult=orbit.size(),stab=48/mult;
  for(int l=0;l<N;l++)if(l!=z0){XYZ qq{};for(int j=0;j<3;j++)qq[j]=M[p][j]-M[l][j];auto it=idx.find(qq);if(it==idx.end()||it->second==z0)continue;int q=it->second;long double co=A(p,q,l);if(!co)continue;
   int w[4]={q,l};add(high[2],w,2,co*ell);
   for(auto t:tri[q]){
    int w[4]={l,t[0],t[1],t[2]};add(high[4],w,4,-u/6*co*t[3]);
    for(int j=0;j<3;j++)if(t[j]==neg(l)){int z[2],n=0;for(int h=0;h<3;h++)if(h!=j)z[n++]=t[h];add(high[2],z,2,-u/6*co*t[3]*s[l]);}
   }
  }
  cerr<<"rep K "<<K[p]<<" high d4 count "<<high[4].size()<<" calls "<<calls<<endl;
  for(int root=0;root<2;root++){
   Dict A0[7];for(int n:{2,4,6})A0[n]=high[n];long double c=cc[root][K[p]],d=dd[root][K[p]];
   rawadd(A0,{z0,p},2*c*r-4*d);rawadd(A0,{z0,z0,z0,p},2*d*r);
   for(auto t:tri[z0]){rawadd(A0,{p,t[0],t[1],t[2]},u/3*c*t[3]);rawadd(A0,{z0,z0,p,t[0],t[1],t[2]},u/3*d*t[3]);}
   for(int n:{2,4,6}){
    vector<vector<long double>> block(n+1,vector<long double>(SZ));long double var=0;int C[7];for(int j=0;j<=n;j++)C[j]=fac(n)/(fac(j)*fac(n-j));
    for(auto[k,c0]:A0[n]){
     int t[6];unpack(k,t,n);XYZ check{};for(int j=0;j<n;j++)for(int h=0;h<3;h++)check[h]+=M[t[j]][h];assert(check==pp);
     long double z=pow(abs(c0.v)+1e-8L*c0.a,2)*mass(t,n)*(1+1e-8L);var+=z;int ix[64]{},iy[64]{},iz[64]{};
     for(int mask=1;mask<(1<<n);mask++){
      int i=__builtin_ctz((unsigned)mask),prev=mask&(mask-1),r0=__builtin_popcount((unsigned)mask);auto q=M[t[i]];ix[mask]=ix[prev]+q[0];iy[mask]=iy[prev]+q[1];iz[mask]=iz[prev]+q[2];int ii=index({ix[mask],iy[mask],iz[mask]});assert(ii>=0&&ii<SZ);block[r0][ii]+=z/C[r0];
     }
    }
    total[root][n]+=var*mult;
    for(int r0=1;r0<=n;r0++)for(int ix=0;ix<SZ;ix++)if(block[r0][ix]){auto q=decode(ix);auto val=block[r0][ix]/stab;for(auto rot0:rot)all[root][n*(n+1)/2+r0][index(R(q,rot0))]+=val;}
   }
  }
 }
 assert(calls<1000000000LL);cout<<setprecision(24)<<"{\"calls\":"<<calls<<",\"rows\":[";
 for(int root=0;root<2;root++){if(root)cout<<",";cout<<"{\"root\":"<<root<<",\"chaos\":[";for(int n:{2,4,6}){if(n!=2)cout<<",";cout<<"{\"degree\":"<<n<<",\"variance_upper\":"<<total[root][n]*(1+1e-8L)<<",\"source_cut_block_square_sum\":["<<total[root][n]*total[root][n]*(1+1e-7L);for(int j=1;j<=n;j++){long double q=0,s0=0;for(auto x:all[root][n*(n+1)/2+j]){q+=x*x;s0+=x;}assert(abs(s0-total[root][n])<1e-8L*max(1.L,total[root][n]));cout<<","<<q*(1+1e-7L);}cout<<"]}";}cout<<"]}";}
 cout<<"]}\n";
}
