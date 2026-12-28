#include<bits/stdc++.h>
#include<cfenv>
using namespace std;using Key=__uint128_t;struct Hash{size_t operator()(Key a)const{return hash<uint64_t>()((uint64_t)a)^hash<uint64_t>()((uint64_t)(a>>64))*0x9e3779b97f4a7c15ULL;}};
using XYZ=array<int,3>;struct Val{long double v=0,a=0;};
constexpr int N=515;vector<XYZ>M;map<XYZ,int>idx;long double s[N],m,r,u;int K[N];using Dict=unordered_map<Key,Val,Hash>;Dict P[7];long long calls=0;
int neg(int k){return N-1-k;}Key pack(int k,int*t,int n){sort(t,t+n);Key z=k;for(int i=0;i<n;i++)z=(z<<10)|t[i];return z;}int unpack(Key z,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=z&1023;z>>=10;}return z;}
long double mass(int*t,int n){long double z=1;int prev=-1,c=0;for(int j=0;j<n;j++){c=t[j]==prev?c+1:1;prev=t[j];z*=c*s[t[j]];}return z;}
void mul(int k,int*a,int na,int*b,int nb,int j,int used,int*t,int n,long double c){
 if(j==na){int w[6],q=n;copy(t,t+n,w);for(int i=0;i<nb;i++)if(!(used>>i&1))w[q++]=b[i];auto &z=P[q][pack(k,w,q)];z.v+=c;z.a+=abs(c);calls++;return;}
 t[n]=a[j];mul(k,a,na,b,nb,j+1,used,t,n+1,c);
 for(int i=0;i<nb;i++)if(!(used>>i&1)&&b[i]==neg(a[j]))mul(k,a,na,b,nb,j+1,used|(1<<i),t,n,c*s[a[j]]);
}
using C=complex<long double>;
C evalwick(int*t,int n,vector<C>&x){
 if(!n)return 1;C y=x[t[0]]*evalwick(t+1,n-1,x);
 for(int i=1;i<n;i++)if(t[i]==neg(t[0])){int w[6],q=0;for(int j=1;j<n;j++)if(j!=i)w[q++]=t[j];y-=s[t[0]]*evalwick(w,q,x);}return y;
}
Dict AM[7];long long mcalls=0;
void orderA(int k,int*t,int n,int j,int used,int*w,int d,long double c){
 if(j==n){int z[6];copy(w,w+d,z);auto &q=AM[d][pack(k,z,d)];q.v+=c;q.a+=abs(c);mcalls++;return;}
 if(used>>j&1){orderA(k,t,n,j+1,used,w,d,c);return;}
 w[d]=t[j];orderA(k,t,n,j+1,used,w,d+1,c);
 for(int h=j+1;h<n;h++)if(!(used>>h&1)&&t[h]==neg(t[j]))orderA(k,t,n,j+1,used|(1<<h),w,d,c*s[t[j]]);
}
void addA(int k,initializer_list<int> t,long double c){int w[6],z[6];copy(t.begin(),t.end(),z);orderA(k,z,t.size(),0,0,w,0,c);}
int fac(int n){int z=1;for(int i=2;i<=n;i++)z*=i;return z;}
int multiplicity(int*t,int n){sort(t,t+n);int f=fac(n),last=-1,z=0;for(int i=0;i<n;i++){z=t[i]==last?z+1:1;last=t[i];f/=z;}return f;}
int main(int argc,char**argv){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST);
 ifstream par("PARAM.txt");par>>m>>r>>u;int v=0;for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++)for(int k=-5;k<=5;k++)if(i*i+j*j+k*k<=25){M.push_back({i,j,k});idx[M.back()]=v;K[v]=9*(i*i+j*j+k*k);s[v]=1/(K[v]+m);v++;}assert(v==N);
 long double V=accumulate(s,s+N,0.L),ell=r-m+u*V/2;
 struct Term{int k,l,n,w[3];long double c;};vector<Term> terms;set<int>need;
 ifstream in(argv[1]);int nn;in>>nn;while(nn--){Term t;in>>t.k>>t.l>>t.n;for(int i=0;i<t.n;i++)in>>t.w[i];in>>t.c;terms.push_back(t);need.insert(t.l);}
 vector<array<int,4>> triples[N];for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  XYZ p{};for(int j=0;j<3;j++)p[j]=M[a][j]+M[b][j]+M[c][j];auto it=idx.find(p);if(it!=idx.end()&&need.count(it->second))triples[it->second].push_back({a,b,c,(a==c?1:(a==b||b==c?3:6))});
 }
 for(auto t:terms){int w[6],b[3]={t.l,0,0};mul(t.k,t.w,t.n,b,1,0,0,w,0,t.c*ell);for(auto z:triples[t.l])mul(t.k,t.w,t.n,z.data(),3,0,0,w,0,t.c*u*z[3]/6);}
 assert(calls<1000000000LL);cerr<<"product Wick calls "<<calls<<endl;
#ifdef DIRECT_FIXTURE
 vector<C>X(N),dg(N),direct(N),pol(N);
 for(int i=0;i<N;i++){auto p=M[i];X[i]=C((K[i]%17+1)/300.L,(p[0]+2*p[1]-3*p[2])/400.L);}
 for(int l:need){dg[l]=(r-m)*X[l];for(auto z:triples[l])dg[l]+=u*z[3]/6.L*X[z[0]]*X[z[1]]*X[z[2]];}
 for(auto t:terms)direct[t.k]+=t.c*evalwick(t.w,t.n,X)*dg[t.l];
 for(int n:{0,2,4,6})for(auto[k,c]:P[n]){int t[6],j=unpack(k,t,n);pol[j]+=c.v*evalwick(t,n,X);}
 long double err=0,mx=0;for(int j=0;j<N;j++){err=max(err,abs(pol[j]-direct[j]));mx=max(mx,abs(direct[j]));}cerr<<setprecision(20)<<"direct max "<<mx<<" fixture error "<<err<<endl;assert(err<1e-10L*max(1.L,mx));
#endif

 set<int> ps;for(auto t:terms)ps.insert(t.k);assert(ps.size()==42);
 long double g,cc[226]{},dd[226]{};ifstream af(argv[2]);af>>g;int kk;while(af>>kk){af>>cc[kk]>>dd[kk];}
 auto coeff=[&](int p,int q,int l){return 2*g*(K[q]-K[p])/(K[p]+K[q]+K[l]+3*m);};
 vector<array<int,4>> ztrip;int z0=N/2;
 for(int i=0;i<N;i++)for(int j=i;j<N;j++)for(int k=j;k<N;k++){XYZ q{};for(int h=0;h<3;h++)q[h]=M[i][h]+M[j][h]+M[k][h];if(q==XYZ({0,0,0}))ztrip.push_back({i,j,k,(i==k?1:(i==j||j==k?3:6))});}
 long double T[N]{},TA[N]{};
 for(int p:ps){long double c=cc[K[p]],d=dd[K[p]];
  addA(p,{z0,p},2*c*r-4*d);addA(p,{z0,z0,z0,p},2*d*r);
  for(auto t:ztrip){addA(p,{p,t[0],t[1],t[2]},u/3*c*t[3]);addA(p,{z0,z0,p,t[0],t[1],t[2]},u/3*d*t[3]);}
  for(int l=0;l<N;l++)if(l!=z0){XYZ q{};for(int h=0;h<3;h++)q[h]=M[p][h]-M[l][h];auto it=idx.find(q);if(it!=idx.end()&&it->second!=z0){long double e=coeff(p,it->second,l)*s[l];T[p]+=e;TA[p]+=abs(e);}}
 }
 // A high vector query in normal-order basis, physical component p.
 auto high=[&](int p,int*w,int n){
  Val v;int prev=-1;
  if(n==2){
   for(int i=0;i<n;i++)if(w[i]!=prev){int l=w[i],q=w[1-i];prev=l;if(q!=z0&&l!=z0){long double e=-ell*coeff(p,q,l);v.v+=e;v.a+=abs(e);}}
   int pairmult=w[0]==w[1]?1:2;long double e=-u/2*pairmult;v.v+=e*T[p];v.a+=abs(e)*TA[p];
  }
  if(n==4)for(int i=0;i<n;i++)if(w[i]!=prev){int l=w[i];prev=l;if(l==z0)continue;XYZ q{};for(int h=0;h<3;h++)q[h]=M[p][h]-M[l][h];auto it=idx.find(q);if(it==idx.end()||it->second==z0)continue;int rest[3],j=0;for(int h=0;h<4;h++)if(h!=i)rest[j++]=w[h];long double e=-u/6*coeff(p,it->second,l)*multiplicity(rest,3);v.v+=e;v.a+=abs(e);}
  return v;
 };
 long double hh[7]{},ha[7]{},mm[7]{},ma[7]{};long long nm=0;
 for(int n:{2,4,6})for(auto[k,c]:P[n]){int t[6],p=unpack(k,t,n),w[6];for(int j=0;j<n;j++)w[j]=neg(t[n-1-j]);long double norm=mass(t,n);auto a=high(p,w,n);hh[n]-=norm*c.v*a.v;ha[n]+=norm*c.a*a.a;auto it=AM[n].find(pack(p,w,n));if(it!=AM[n].end()){mm[n]-=norm*c.v*it->second.v;ma[n]+=norm*c.a*it->second.a;nm++;}}
 cout<<setprecision(24)<<"{\"hodge_calls\":"<<calls<<",\"mix_calls\":"<<mcalls<<",\"mix_matches\":"<<nm<<",\"high_mean_by_degree\":[";
 for(int n:{2,4,6}){if(n!=2)cout<<",";cout<<"["<<n<<","<<hh[n]<<","<<ha[n]<<"]";}cout<<"],\"mix_mean_by_degree\":[";
 for(int n:{2,4,6}){if(n!=2)cout<<",";cout<<"["<<n<<","<<mm[n]<<","<<ma[n]<<"]";}cout<<"]}\n";
}
