#include<bits/stdc++.h>
#include<cfenv>
using namespace std;using Key=__uint128_t;struct Hash{size_t operator()(Key a)const{return hash<uint64_t>()((uint64_t)a)^ (hash<uint64_t>()((uint64_t)(a>>64))*0x9e3779b97f4a7c15ULL);}};
using XYZ=array<int,3>;struct Val{long double v=0,a=0;};
constexpr int N=515;vector<XYZ> M;map<XYZ,int> idx;long double s[N];int K[N];using Dict=unordered_map<Key,Val,Hash>;Dict raw[8],wick[8];
int neg(int k){return N-1-k;}Key pack(int*t,int n){sort(t,t+n);Key k=0;for(int i=0;i<n;i++)k=(k<<10)|t[i];return k;}void unpack(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&1023;k>>=10;}}
long long rawcalls=0,wickcalls=0;
void add(Dict&d,int*t,int n,long double c,long double aa=-1){int u[7];copy(t,t+n,u);auto &z=d[pack(u,n)];z.v+=c;z.a+=aa<0?abs(c):aa;}
void order(int*t,int n,int j,int used,int*l,int m,long double v,long double a){
 if(j==n){add(wick[m],l,m,v,a);wickcalls++;return;}
 if(used>>j&1){order(t,n,j+1,used,l,m,v,a);return;}
 l[m]=t[j];order(t,n,j+1,used,l,m+1,v,a);
 for(int k=j+1;k<n;k++)if(!(used>>k&1)&&neg(t[j])==t[k])order(t,n,j+1,used|(1<<k),l,m,v*s[t[j]],a*s[t[j]]);
}
vector<array<int,4>> triples[N];int fac(int n){int d=1;for(int j=2;j<=n;j++)d*=j;return d;}int choose(int n,int k){return fac(n)/(fac(k)*fac(n-k));}
long double normmass(int*t,int n){long double z=1;int prev=-1,m=0;for(int j=0;j<n;j++){m=t[j]==prev?m+1:1;prev=t[j];z*=m*s[t[j]];}return z;}
long double m,r,u,S[3],rate[3];
void D(vector<int> t,vector<int> extra,long double c){
 // D applied to first monomial, extra is multiplied after derivative.
 int z[7];copy(t.begin(),t.end(),z);copy(extra.begin(),extra.end(),z+t.size());int n=t.size()+extra.size();
 long double lin=0;for(int q:t){int jj=K[q]==9?0:(K[q]==18?1:2);assert(K[q]==9||K[q]==18||K[q]==45);lin+=rate[jj]-K[q]-r;}add(raw[n],z,n,c*lin);rawcalls++;
 for(int j=0;j<(int)t.size();j++){
  int a[7],k=0;for(int l=0;l<n;l++)if(l!=j)a[k++]=z[l];
  for(auto tri:triples[t[j]]){
   a[k]=tri[0];a[k+1]=tri[1];a[k+2]=tri[2];add(raw[n+2],a,n+2,-c*u*tri[3]/6);rawcalls++;
  }
 }
}
int main(int argc,char**argv){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST);
 cin>>m>>r>>u>>S[0]>>S[1]>>S[2]>>rate[0]>>rate[1]>>rate[2];int v=0;for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++)for(int k=-5;k<=5;k++)if(i*i+j*j+k*k<=25){M.push_back({i,j,k});idx[M.back()]=v;K[v]=9*(i*i+j*j+k*k);s[v]=1/(K[v]+m);v++;}assert(v==N);
 int rmode=atoi(argv[1]);set<int> needed;set<array<int,3>> orbit;array<XYZ,3> C={{{1,0,0},{-1,-1,0},{2,1,0}}};XYZ perm={0,1,2};
 do{for(int a:{-1,1})for(int b:{-1,1})for(int c:{-1,1}){array<int,3>t{};for(int j=0;j<3;j++){t[j]=idx.at({a*C[j][perm[0]],b*C[j][perm[1]],c*C[j][perm[2]]});needed.insert(t[j]);}orbit.insert(t);}}while(next_permutation(perm.begin(),perm.end()));assert(orbit.size()==24);
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){
  XYZ p{};for(int j=0;j<3;j++)p[j]=M[a][j]+M[b][j]+M[c][j];auto it=idx.find(p);if(it!=idx.end()&&needed.count(it->second))triples[it->second].push_back({a,b,c,(a==c?1:(a==b||b==c?3:6))});
 }
 long double om=rate[0]+rate[1]+rate[2],a=(om-2*rate[rmode])/(om+2*rate[rmode]),Di=1/(2*S[rmode]*S[rmode]),beta=4*Di*(1+a*2)/om;
 long double g=1/(2*S[0]*S[1]*S[2]),f=1/(S[rmode]*S[rmode]);
 for(auto t:orbit){
  vector<int> F={t[rmode],neg(t[rmode])};
  for(int sign=0;sign<2;sign++){
   vector<int> G={neg(t[0]),t[1],t[2]};if(sign)for(int&i:G)i=neg(i);
   D(G,F,(1-a)*f*g/24);D(G,{},-beta*g/24);D(F,G,-(1+a)*f*g/24);
  }
 }
 cerr<<"raw calls "<<rawcalls<<" sizes "<<raw[3].size()<<" "<<raw[5].size()<<" "<<raw[7].size()<<endl;
#ifdef DIRECT_FIXTURE
 using Z=complex<long double>;vector<Z>X(N),res(N);for(int i=0;i<N;i++){auto p=M[i];X[i]=Z((K[i]%17+1)/300.L,(p[0]+2*p[1]-3*p[2])/400.L);}for(int i:needed){res[i]=(rate[K[i]==9?0:(K[i]==18?1:2)]-K[i]-r)*X[i];for(auto t:triples[i])res[i]-=u/6*t[3]*X[t[0]]*X[t[1]]*X[t[2]];}
 Z ref=0,pol=0;for(auto t:orbit){int p=t[rmode];auto F0=norm(X[p])*f;auto DF=(X[p]*res[neg(p)]+X[neg(p)]*res[p])*f;auto q=neg(t[0]),w=t[1],e=t[2];Z prod=X[q]*X[w]*X[e],dp=res[q]*X[w]*X[e]+X[q]*res[w]*X[e]+X[q]*X[w]*res[e];ref+=(((1-a)*F0-beta)*2*g*dp.real()-(1+a)*2*g*prod.real()*DF)/24.L;}
 for(int n:{3,5,7})for(auto[k,v]:raw[n]){int t[7];unpack(k,t,n);Z w=v.v;for(int j=0;j<n;j++)w*=X[t[j]];pol+=w;}
 cerr<<setprecision(16)<<"fixture "<<ref<<" "<<pol<<" error "<<abs(ref-pol)<<endl;assert(abs(ref-pol)<1e-10L);
#endif
 for(int n:{3,5,7}){for(auto[k,v]:raw[n]){int t[7],l[7];unpack(k,t,n);order(t,n,0,0,l,0,v.v,v.a);}raw[n].clear();raw[n].rehash(0);}
 cerr<<"wick calls "<<wickcalls<<endl;
 assert(rawcalls<1000000000LL&&wickcalls<1000000000LL);
 cout<<setprecision(24)<<"{\"camera_index\":"<<rmode<<",\"raw_calls\":"<<rawcalls<<",\"wick_calls\":"<<wickcalls<<",\"orbit\":"<<orbit.size()<<",\"chaos\":[";
 Dict exact[8],tr1[8];long double V=0;for(int j=0;j<N;j++)V+=s[j];long double ell=m-r-u*V/2;
 long long tcalls=0;map<XYZ,long double> s2;for(int i=0;i<N;i++)for(int j=0;j<N;j++){XYZ p;for(int z=0;z<3;z++)p[z]=M[i][z]+M[j][z];s2[p]+=s[i]*s[j];}
 long double vpsi[8]{};
 for(int n:{1,3,5,7}){
  for(auto[k,v]:wick[n]){
   int t[7];unpack(k,t,n);bool zz=false;long double denom=0;for(int j=0;j<n;j++){zz|=t[j]==N/2;denom+=K[t[j]]+m;}
   if(zz){add(exact[n],t,n,v.v,v.a);continue;}
   long double c=v.v/denom,ca=v.a/denom;
   vpsi[n]+=pow(abs(c)+1e-8L*ca,2)*normmass(t,n)*(1+1e-8L);
   // δL linear mean-field Wick drift, exact n and n−2 terms.
   add(exact[n],t,n,n*ell*c,n*abs(ell)*ca);
   for(int j=0;j<n;j++)for(int h=0;h<n;h++)if(h!=j&&t[h]==neg(t[j])){
    int w[7],k0=0;for(int i=0;i<n;i++)if(i!=j&&i!=h)w[k0++]=t[i];
    add(exact[n-2],w,n-2,ell*c*s[t[h]],abs(ell)*ca*s[t[h]]);
   }
   // Cubic normal product. r0 handled separate operator; r1 traced exact,
   // r2/r3 fully expanded exact before norm.
   for(int j=0;j<n;j++)for(int mask=1;mask<(1<<n);mask++){
    if(mask>>j&1)continue;int rr=__builtin_popcount((unsigned)mask);if(rr>3)continue;
    int w[7],k0=0;XYZ p=M[t[j]];long double mass=1;
    for(int h=0;h<n;h++)if(h!=j){if(mask>>h&1){mass*=s[t[h]];for(int z=0;z<3;z++)p[z]+=M[t[h]][z];}else w[k0++]=t[h];}
    long double coeff=-u/6*fac(3)/fac(3-rr)*mass;
    if(rr==1){add(tr1[n],w,k0,c*coeff,ca*abs(coeff));tcalls++;}
    if(rr==2){auto it=idx.find(p);if(it!=idx.end()){w[k0++]=it->second;add(exact[n-2],w,k0,c*coeff,ca*abs(coeff));tcalls++;}}
    if(rr==3&&p==XYZ({0,0,0})){add(exact[n-4],w,k0,c*coeff,ca*abs(coeff));tcalls++;}
   }
  }
  wick[n].clear();wick[n].rehash(0);
 }
 cerr<<"trace calls "<<tcalls<<endl;assert(tcalls<1000000000LL);
 bool first=true;for(int n:{1,3,5,7}){
  long double v=0,v1=0;for(auto[k,c]:exact[n]){int t[7];unpack(k,t,n);long double z=pow(abs(c.v)+1e-8L*c.a,2)*normmass(t,n)*(1+1e-8L);v+=z;}
  int m0=n-2;if(m0>=0)for(auto[k,c]:tr1[n]){int t[7];unpack(k,t,m0);XYZ p{};for(int i=0;i<m0;i++)for(int j=0;j<3;j++)p[j]-=M[t[i]][j];long double z=pow(abs(c.v)+1e-8L*c.a,2)*normmass(t,m0)*(1+1e-8L);v1+=z*s2[p]*fac(n)/fac(m0);}
  if(!first)cout<<",";first=false;cout<<"{\"degree\":"<<n<<",\"exact_zeropos_linear_r2r3_variance_upper\":"<<v*(1+1e-8L)<<",\"r1_trace_sym_upper_variance\":"<<v1*(1+1e-8L)<<",\"r1_trace_count\":"<<tr1[n].size()<<",\"exact_count\":"<<exact[n].size()<<",\"psi_variance_upper\":"<<vpsi[n]*(1+1e-8L)<<"}";
 }
 cout<<"]}\n";
}
