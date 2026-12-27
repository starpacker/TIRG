// Compact signed Wick contraction for fixed canonical passive backward residual.
// Numerical coefficient algebra; not interval certified.
#include <bits/stdc++.h>
using namespace std; using U=uint64_t; using W=vector<int>; using LD=long double;
const int N=123; vector<array<int,3>> kv; map<array<int,3>,int> ix;
int neg[N]; LD q[N],v[N],dv[N],k2[N],cl,tt; vector<pair<W,int>> opts[N][4];
using Map=unordered_map<U,LD>; unordered_map<U,Map> A; unsigned long long adds=0; U blocks=1,block=0;
U enc(W w,int bits=7){sort(w.begin(),w.end());U x=1;for(int i:w)x=(x<<bits)|i;return x;}
W dec(U x,int bits=7){W w;while(x>1){w.push_back(x&((1ull<<bits)-1));x>>=bits;}reverse(w.begin(),w.end());return w;}
U reflect(U x){U r=1;while(x>1){r=(r<<7)|neg[x&127];x>>=7;}return r;}
int fact(int n){int f=1;while(n>1)f*=n--;return f;}
int mult(const W&w){int m=fact(w.size());for(int i=0,j;i<(int)w.size();i=j){for(j=i+1;j<(int)w.size()&&w[j]==w[i];j++);m/=fact(j-i);}return m;}
int idx(array<int,3>k){auto i=ix.find(k);return i==ix.end()?-1:i->second;}
void conv(W w,W u,LD c,Map&P){if(w.empty()){P[enc(u)]+=c;return;}int i=w[0];w.erase(w.begin());W z=u;z.push_back(i);conv(w,z,c,P);for(int j=0;j<(int)w.size();j++)if(w[j]==neg[i]){W r=w;r.erase(r.begin()+j);conv(r,u,c*dv[i],P);}}
void applyC(W w,LD a,Map&Q){for(int j=0;j<(int)w.size();j++){int i=w[j];W r=w;r.erase(r.begin()+j);for(int rank:{1,3})for(int mask=0;mask<(1<<(int)r.size());mask++){int z=__builtin_popcount((unsigned)mask);if(z>rank)continue;auto tar=kv[i];W ext;LD c=a*(rank==1?cl:-1.L/6)*fact(rank)/fact(rank-z);for(int l=0;l<(int)r.size();l++){if(mask>>l&1){for(int h=0;h<3;h++)tar[h]+=kv[r[l]][h];c*=v[r[l]];}else ext.push_back(r[l]);}int n=rank-z;if(n==0){if(tar==array<int,3>{0,0,0})Q[enc(ext)]+=c;continue;}int k=idx(tar);
 // Output sum can exceed physical cutoff for rank>=2; dynamically enumerate arbitrary momentum.
 if(n==1){if(k>=0){ext.push_back(k);Q[enc(ext)]+=c;}continue;}
 if(k>=0){for(auto&[u,m]:opts[k][n]){W e=ext;e.insert(e.end(),u.begin(),u.end());Q[enc(e)]+=c*m;}continue;}
 for(int p=0;p<N;p++){if(n==2){int j=idx({tar[0]-kv[p][0],tar[1]-kv[p][1],tar[2]-kv[p][2]});if(j>=p){W e=ext;e.push_back(p);e.push_back(j);Q[enc(e)]+=c*(p==j?1:2);}}else for(int j=p;j<N;j++){int l=idx({tar[0]-kv[p][0]-kv[j][0],tar[1]-kv[p][1]-kv[j][1],tar[2]-kv[p][2]-kv[j][2]});if(l>=j){W e=ext,u={p,j,l};e.insert(e.end(),u.begin(),u.end());Q[enc(e)]+=c*mult(u);}}}
 }}}
LD rc(int a,int b,bool herm){int s=a/N,i=a%N,u=b/N,j=b%N;if(herm?i!=j:neg[i]!=j)return 0;LD x=.004L*s,y=.004L*u,z=k2[i]+1.5L;return (expl(-z*fabsl(x-y))-expl(-z*(2*tt-x-y)))/z;}
void pastmul(const W&past,int j,W w,W u,LD c){if(!c)return;if(j==(int)past.size()){U a=enc(w); U h=min(a,reflect(a));h^=h>>33;h*=0xff51afd7ed558ccdULL;h^=h>>33;if(h%blocks==block){A[enc(u,9)][a]+=c;adds++;}return;}int a=past[j],s=a/N,i=a%N;LD f=c*expl(-(k2[i]+1.5L)*(tt-.004L*s));W z=w;z.push_back(i);pastmul(past,j+1,z,u,f);for(int j0=0;j0<(int)w.size();j0++)if(w[j0]==neg[i]){z=w;z.erase(z.begin()+j0);pastmul(past,j+1,z,u,f*v[i]);}z=u;z.push_back(a);pastmul(past,j+1,w,z,c);for(int j0=0;j0<(int)u.size();j0++){LD p=rc(a,u[j0],false);if(p){z=u;z.erase(z.begin()+j0);pastmul(past,j+1,w,z,c*p);}}}
LD gram(W u,W w,bool herm=true){if(u.size()!=w.size())return 0;if(u.empty())return 1;int i=u[0];u.erase(u.begin());LD z=0;for(int j=0;j<(int)w.size();j++){LD c=rc(i,w[j],herm);if(c){W r=w;r.erase(r.begin()+j);z+=c*gram(u,r,herm);}}return z;}
LD wt(U a){W w=dec(a);LD x=fact(w.size())/(LD)mult(w);for(int i:w)x*=v[i];return x;}
int main(int argc,char**argv){if(argc!=2 && argc!=4)return 1;if(argc==4){blocks=stoull(argv[2]);block=stoull(argv[3]);if(!blocks||block>=blocks)return 1;}for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){int i=kv.size();kv.push_back({x,y,z});ix[kv.back()]=i;k2[i]=9*(x*x+y*y+z*z);q[i]=k2[i]+2.974L;v[i]=1/(k2[i]+1.5L);dv[i]=v[i]-1/q[i];cl-=v[i]/2;}cl+=1.974L;
for(int k=0;k<N;k++){auto a=kv[k];neg[k]=idx({-a[0],-a[1],-a[2]});for(int i=0;i<N;i++){int j=idx({a[0]-kv[i][0],a[1]-kv[i][1],a[2]-kv[i][2]});if(j>=i){W w={i,j};opts[k][2].push_back({w,mult(w)});}for(j=i;j<N;j++){int l=idx({a[0]-kv[i][0]-kv[j][0],a[1]-kv[i][1]-kv[j][1],a[2]-kv[i][2]-kv[j][2]});if(l>=j){W w={i,j,l};opts[k][3].push_back({w,mult(w)});}}}}
ifstream in(argv[1]);int groups;in>>groups>>tt;for(int g=0;g<groups;g++){int np,nw;in>>np>>nw;W p;for(int j=0;j<np;j++){int s,i;in>>s>>i;p.push_back(s*N+i);}Map P,Q;for(int j=0;j<nw;j++){int n;LD c;in>>n>>c;W w(n);for(int &i:w)in>>i;conv(w,{},c,P);}for(auto [w,c]:P)if(c)applyC(dec(w),c,Q);cerr<<"group "<<g+1<<"/"<<groups<<" P="<<P.size()<<" Q="<<Q.size()<<endl;for(auto [w,c]:Q)if(c)pastmul(p,0,dec(w),{},c);unsigned long long n=0;for(auto&[u,a]:A)n+=a.size();cerr<<"A "<<A.size()<<" "<<n<<" adds "<<adds<<endl;}
LD total=0,absum=0,pseudo=0,pabs=0,rs[10]={},ps[10]={}; Map mass;for(auto&[u,M]:A)for(auto&[w,J]:A){
 LD g=gram(dec(u,9),dec(w,9)),p=gram(dec(u,9),dec(w,9),false);if(!g&&!p)continue;
 const Map *X=&M,*Y=&J;if(X->size()>Y->size())swap(X,Y);
 W res=dec(X==&M?u:w,9);for(int &i:res)i%=N;
 for(auto [a,c]:*X){LD weight=wt(a);W full=dec(a);full.insert(full.end(),res.begin(),res.end());int rank=full.size();U key=enc(full);key=min(key,reflect(key));if(g){auto b=Y->find(a);if(b!=Y->end()){LD z=c*b->second*g*weight;total+=z;rs[rank]+=z;absum+=fabsl(z);mass[key]+=z/2;}}
 if(p){auto b=Y->find(reflect(a));if(b!=Y->end()){LD z=c*b->second*p*weight;pseudo+=z;ps[rank]+=z;pabs+=fabsl(z);mass[key]+=z/2;}}}
}
cerr<<"mass words "<<mass.size()<<endl;
 const int S=25, C=S*S*S;static LD hist[9][9][C];LD negmass=0,tot=0;
 auto code=[](array<int,3>p){assert(abs(p[0])<=12&&abs(p[1])<=12&&abs(p[2])<=12);return (p[0]+12)*625+(p[1]+12)*25+p[2]+12;};
 for(auto [a,m]:mass){W w=dec(a);int n=w.size();array<int,3> k={0,0,0};for(int i:w)for(int j=0;j<3;j++)k[j]+=kv[i][j];assert((k==array<int,3>{0,0,0}));if(m<0)negmass+=-m;tot+=m;
   array<int,3> sub[256];sub[0]={0,0,0};for(int b=0;b<(1<<n);b++){if(b){int j=__builtin_ctz((unsigned)b);sub[b]=sub[b&(b-1)];for(int h=0;h<3;h++)sub[b][h]+=kv[w[j]][h];}int r=__builtin_popcount((unsigned)b);if(r>n/2)continue;int comb=fact(n)/fact(r)/fact(n-r);auto q=sub[b];int c=code(q),d=code({-q[0],-q[1],-q[2]});hist[n][r][c]+=m/(2*comb);hist[n][r][d]+=m/(2*comb);}}
 cout<<setprecision(18)<<"{\"scope\":\"numeric reduced-chaos total-momentum histogram, real conjugate paired\",\"t\":"<<tt<<",\"mass_words\":"<<mass.size()<<",\"mass_sum\":"<<tot<<",\"negative_mass\":"<<negmass<<",\"rows\":[";
 bool first=true;for(int n=0;n<=8;n++)for(int r=0;r<=n/2;r++){if(!first)cout<<",";first=false;cout<<"{\"rank\":"<<n<<",\"contract\":"<<r<<",\"hist\":[";bool ff=true;for(int k=0;k<C;k++)if(hist[n][r][k]){if(!ff)cout<<",";ff=false;cout<<"["<<k/625-12<<","<<(k/25)%25-12<<","<<k%25-12<<","<<hist[n][r][k]<<"]";}cout<<"]}";}cout<<"]}"<<endl;
}
