#include <bits/stdc++.h>
#include <cfenv>
using namespace std;using Key=uint64_t;constexpr int N=123,R=246;
struct Mode{int x,y,z,K,Q;};vector<Mode>M;map<array<int,3>,int>idx;
int rev(int i){return i/N*N+N-1-i%N;}long double var(int i){return i<N?5.L/(5*M[i%N].K+12):1.L/500;}long double drift(int i){return (1000-M[i].Q)/1000.L;}long double D(int i){return (10000-(10*M[i].K+17))/10000.L;}
struct Val{long double v=0,a=0;};unordered_map<Key,Val> raw[6],wick[6],score[4];
Key pack(int*t,int n){sort(t,t+n);Key k=0;for(int i=0;i<n;i++)k=(k<<8)|t[i];return k;}void unpack(Key k,int*t,int n){for(int j=n-1;j>=0;j--){t[j]=k&255;k>>=8;}}
long long acalls=0,wcalls=0;
void subst(int*t,int n,int j,int*u,long double v){
 if(j==n){assert(isfinite(v)&&(v==0||isnormal(v)));int v0[5];copy(u,u+n,v0);Key k=pack(v0,n);auto &z=raw[n][k];z.v+=v;z.a+=abs(v);acalls++;return;}
 if(t[j]<N){u[j]=t[j];subst(t,n,j+1,u,v);}else{
  int i=t[j]-N;u[j]=i;subst(t,n,j+1,u,v*drift(i));u[j]=i+N;subst(t,n,j+1,u,v);
 }
}
void add(initializer_list<int> l,long double c){int t[5],u[5];copy(l.begin(),l.end(),t);subst(t,l.size(),0,u,c);}
void order(int*t,int n,int j,int used,int*l,int m,long double v,long double a){
 if(j==n){assert(isfinite(v)&&isfinite(a)&&(v==0||isnormal(v))&&(a==0||isnormal(a)));int u[5];copy(l,l+m,u);auto &z=wick[m][pack(u,m)];z.v+=v;z.a+=a;wcalls++;return;}
 if(used>>j&1){order(t,n,j+1,used,l,m,v,a);return;}
 l[m]=t[j];order(t,n,j+1,used,l,m+1,v,a);
 for(int k=j+1;k<n;k++)if(!(used>>k&1)&&rev(t[j])==t[k])order(t,n,j+1,used|(1<<k),l,m,v*var(t[j]),a*var(t[j]));
}
int fac(int k){int z=1;for(int i=2;i<=k;i++)z*=i;return z;}int comb(int n,int k){return fac(n)/fac(k)/fac(n-k);}
long double nrm(int*t,int n,int&e,int&m){
 e=m=0;long double v=1;int prev=-1,j=0;
 for(int i=0;i<n;i++){e+=t[i]<N;m+=t[i]>=N;j=t[i]==prev?j+1:1;prev=t[i];v*=j*var(t[i]);}return v;
}
int main(){
 assert(numeric_limits<long double>::digits>=64&&numeric_limits<long double>::is_iec559&&fegetround()==FE_TONEAREST);
 int n;cin>>n;assert(n==N);for(int i=0;i<N;i++){Mode m;cin>>m.x>>m.y>>m.z>>m.K;m.Q=m.K+1;M.push_back(m);idx[{m.x,m.y,m.z}]=i;}
 vector<array<int,3>> triples[N];
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  auto a=M[i],b=M[j];auto it=idx.find({a.x+b.x,a.y+b.y,a.z+b.z});int c=-9*(a.x*b.x+a.y*b.y+a.z*b.z);
  if(it!=idx.end()&&c){int t[3]={i,j,rev(it->second)+N};auto &v=score[3][pack(t,3)];long double co=c/50.L;v.v+=co;v.a+=abs(co);
   if(rev(i)==j){int u[1]={rev(it->second)+N};auto &w=score[1][pack(u,1)];w.v+=co*var(i);w.a+=abs(co*var(i));}
  }
  for(int k=0;k<N;k++){auto d=M[k];auto it=idx.find({a.x+b.x+d.x,a.y+b.y+d.y,a.z+b.z+d.z});if(it!=idx.end())triples[it->second].push_back({i,j,k});}
 }
 set<array<int,3>> orbits;array<array<int,3>,3>C={{{1,0,0},{1,1,0},{-2,-1,0}}};array<int,3> perm={0,1,2};
 do{for(int a:{-1,1})for(int b:{-1,1})for(int c:{-1,1}){
  array<int,3>y{};for(int j=0;j<3;j++)y[j]=idx.at({a*C[j][perm[0]],b*C[j][perm[1]],c*C[j][perm[2]]});orbits.insert(y);
 }}while(next_permutation(perm.begin(),perm.end()));
 assert(orbits.size()==24);
 long double cw[3]={-32214523903207487.L/100000000000000000.L,55769820959041455.L/1000000000000000000.L,-9450461216465383.L/10000000000000000.L};
 for(auto t:orbits)for(int l=0;l<3;l++){
  int p=t[(l+1)%3],q=t[(l+2)%3],r=t[l];long double dp=D(p),dq=D(q),da=dp*dq,db=D(r),P=1+da+db+da*da+da*db+db*db;
  long double w=cw[l]*P/orbits.size(),b=.7L*w*(dp+dq+1);
#ifdef CENTERED_BULK
   b=.955L*b+45.L*w*(2-da-db);w*=.955L;
#endif
  add({p,q,r+N},b);add({p+N,q+N,r},-b);
  for(auto a:triples[q]){
   add({p,a[0],a[1],a[2],r+N},-w*dp/6);
   add({p+N,a[0]+N,a[1]+N,a[2]+N,r},w*dp/6);
  }
  for(auto a:triples[p]){
   add({q,a[0],a[1],a[2],r+N},-w*dq/6);
   add({q+N,a[0]+N,a[1]+N,a[2]+N,r},w*dq/6);
  }
  for(auto a:triples[r]){
   add({p,q,a[0]+N,a[1]+N,a[2]+N},-w/6);
   add({p+N,q+N,a[0],a[1],a[2]},w/6);
  }
 }
#ifdef DIRECT_FIXTURE
 using Z=complex<long double>;vector<Z>X(N),Y(N),eta(N);
 for(int i=0;i<N;i++){auto m=M[i];X[i]=Z((m.K%7+1)/700.L,(m.x+2*m.y-3*m.z)/900.L);eta[i]=Z((m.K%5-2)/1100.L,(2*m.x-m.y+m.z)/1300.L);Y[i]=drift(i)*X[i]+eta[i];}for(int i=0;i<N;i++)assert(abs(X[i]-conj(X[N-1-i]))<1e-20L);
 vector<Z> rx(N),ry(N);
 for(int k=0;k<N;k++){rx[k]=.7L*X[k];ry[k]=.7L*Y[k];for(auto a:triples[k]){rx[k]-=X[a[0]]*X[a[1]]*X[a[2]]/6.L;ry[k]-=Y[a[0]]*Y[a[1]]*Y[a[2]]/6.L;}}
 Z exact=0,poly=0;
 for(auto t:orbits)for(int l=0;l<3;l++){int p=t[(l+1)%3],q=t[(l+2)%3],r=t[l];long double dp=D(p),dq=D(q),da=dp*dq,db=D(r),P=1+da+db+da*da+da*db+db*db;
  Z ax=dp*X[p]*rx[q]+dq*X[q]*rx[p],ay=dp*Y[p]*ry[q]+dq*Y[q]*ry[p],bx=rx[r],by=ry[r];
#ifdef CENTERED_BULK
  ax=.955L*ax+45.L*(1-da)*X[p]*X[q];ay=.955L*ay+45.L*(1-da)*Y[p]*Y[q];bx=.955L*bx+45.L*(1-db)*X[r];by=.955L*by+45.L*(1-db)*Y[r];
#endif
  exact+=cw[l]*P/orbits.size()*(ax*Y[r]-ay*X[r]+X[p]*X[q]*by-Y[p]*Y[q]*bx);
 }
 long double mass=0;
 for(int n:{3,5})for(auto[k,v]:raw[n]){int t[5];unpack(k,t,n);Z z=v.v;for(int j=0;j<n;j++)z*=t[j]<N?X[t[j]]:eta[t[j]-N];poly+=z;mass+=abs(z);}
 assert(abs(poly-exact)<1e-12L*max(1.L,mass));cerr<<setprecision(18)<<"direct fixture exact "<<exact<<" polynomial "<<poly<<" abs error "<<abs(poly-exact)<<" mass "<<mass<<endl;
#endif
 for(int n:{3,5})for(auto[k,v]:raw[n]){int t[5],u[5];unpack(k,t,n);order(t,n,0,0,u,0,v.v,v.a);}
 assert(acalls<1000000000LL&&wcalls<1000000000LL);
 cerr<<"raw "<<acalls<<" groups "<<raw[3].size()<<" "<<raw[5].size()<<" wick "<<wcalls<<endl;
 long double Wn[6][6]{},Sn[4][4]{};long long Wc[6][6]{},Sc[4][4]{};map<array<int,3>,long double> blocks[4][4][4][4];
 for(int n:{1,3,5})for(auto[k,a]:wick[n]){
  int t[5],e,m;unpack(k,t,n);long double z=nrm(t,n,e,m);long double q=(abs(a.v)+1e-8L*a.a)*(abs(a.v)+1e-8L*a.a)*z*(1+1e-8L);
  assert(isfinite(q)&&q>=0&&(q==0||isnormal(q)));Wn[e][m]+=q;Wc[e][m]++;
 }
 for(int n:{1,3})for(auto[k,a]:score[n]){
  int t[3],e,m;unpack(k,t,n);long double z=nrm(t,n,e,m);long double q=(abs(a.v)+1e-8L*a.a)*(abs(a.v)+1e-8L*a.a)*z*(1+1e-8L);
  Sn[e][m]+=q;Sc[e][m]++;
  for(int xmask=0;xmask<(1<<e);xmask++)for(int nmask=0;nmask<(1<<m);nmask++){
   int r=__builtin_popcount((unsigned)xmask),s=__builtin_popcount((unsigned)nmask);array<int,3>p{};
   for(int j=0;j<e;j++)if(xmask>>j&1){auto a=M[t[j]];p[0]+=a.x;p[1]+=a.y;p[2]+=a.z;}
   for(int j=0;j<m;j++)if(nmask>>j&1){auto a=M[t[e+j]%N];p[0]+=a.x;p[1]+=a.y;p[2]+=a.z;}
   blocks[e][m][r][s][p]+=q/(comb(e,r)*comb(m,s));
  }
 }
 long double mean=0,ab=0;long long matches=0;
 for(int n:{1,3})for(auto[k,a]:score[n]){
  int t[3],u[3],e,m;unpack(k,t,n);for(int j=0;j<n;j++)u[j]=rev(t[j]);auto it=wick[n].find(pack(u,n));if(it==wick[n].end())continue;
  long double v=nrm(t,n,e,m);mean+=v*a.v*it->second.v;ab+=v*a.a*it->second.a;matches++;
 }
 cout<<setprecision(24)<<"{\"raw_calls\":"<<acalls<<",\"wick_calls\":"<<wcalls<<",\"orbits\":"<<orbits.size()<<",\"mean\":"<<mean<<",\"mean_abs_mass\":"<<ab<<",\"mean_matches\":"<<matches<<",\"W\":[";
 bool cm=false;for(int e=0;e<6;e++)for(int m=0;m<6-e;m++)if(Wc[e][m]){if(cm)cout<<",";cm=true;cout<<"{\"source\":"<<e<<",\"noise\":"<<m<<",\"variance\":"<<Wn[e][m]*(1+1e-8L)<<",\"count\":"<<Wc[e][m]<<"}";}
 cout<<"],\"score\":[";cm=false;for(int e=0;e<4;e++)for(int m=0;m<4-e;m++)if(Sc[e][m]){
  if(cm)cout<<",";cm=true;cout<<"{\"source\":"<<e<<",\"noise\":"<<m<<",\"variance\":"<<Sn[e][m]*(1+1e-8L)<<",\"B\":[";bool c2=false;
  for(int r=0;r<=e;r++)for(int s=0;s<=m;s++){long double v=0;for(auto[k,z]:blocks[e][m][r][s])v=max(v,z);if(c2)cout<<",";c2=true;cout<<"["<<r<<","<<s<<","<<v*(1+1e-8L)<<"]";}cout<<"]}";
 }cout<<"]}\n";
}
