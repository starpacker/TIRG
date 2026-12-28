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

 cout<<setprecision(24)<<"{\"calls\":"<<calls<<",\"chaos\":[";bool first=true;
 for(int n:{2,4,6}){
  Dict div;long double zE=0,zE1=0;
  for(auto[k,c]:P[n]){int t[7];int j=unpack(k,t,n);long double den=K[j]+m;for(int i=0;i<n;i++)den+=K[t[i]]+m;long double h=pow(abs(c.v)+1e-8L*c.a,2)*mass(t,n)*(1+1e-8L);zE+=h;zE1+=h/den;t[n]=j;auto &q=div[pack(0,t,n+1)];q.v-=(K[j]+m)*c.v;q.a+=(K[j]+m)*c.a;}
  long double gradlo=0,gradhi=0,invlo=0;for(auto[k,c]:div){int t[7];unpack(k,t,n+1);long double den=0;for(int i=0;i<n+1;i++)den+=K[t[i]]+m;long double w=mass(t,n+1),lo=pow(max(0.L,abs(c.v)-1e-8L*c.a),2)*w*(1-1e-8L),hi=pow(abs(c.v)+1e-8L*c.a,2)*w*(1+1e-8L);gradlo+=lo/den;gradhi+=hi/den;invlo+=lo/(den*den);}
  long double SS=max(0.L,zE*(1+1e-8L)-gradlo*(1-1e-8L));long double BB=2*max(0.L,zE1*(1+1e-8L)-invlo*(1-1e-8L));
  if(!first)cout<<",";first=false;cout<<"{\"degree\":"<<n<<",\"Z_var_upper\":"<<zE*(1+1e-8L)<<",\"gradient_var_lower\":"<<gradlo*(1-1e-8L)<<",\"gradient_var_upper\":"<<gradhi*(1+1e-8L)<<",\"solenoidal_var_upper\":"<<SS<<",\"B2_HS_var_upper\":"<<BB<<",\"div_count\":"<<div.size()<<"}";
 }cout<<"]}\n";
}
