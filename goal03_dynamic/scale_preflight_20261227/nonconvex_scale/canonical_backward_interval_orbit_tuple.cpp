// Compact signed Wick contraction for fixed canonical passive backward residual.
// Outward coefficient arithmetic, time-cell inputs from rational exporter.
#include <bits/stdc++.h>
using namespace std; using U=uint64_t; using W=vector<int>; // IEEE754 nearest + one representable step outward, no fast-math.
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
inline double down(double x){if(isnan(x))abort();if(x==0.)return -numeric_limits<double>::denorm_min();if(x==-INFINITY)return x;uint64_t a;memcpy(&a,&x,8);a+=(x<0?1:~0ull);memcpy(&x,&a,8);return x;}
inline double up(double x){if(isnan(x))abort();if(x==0.)return numeric_limits<double>::denorm_min();if(x==INFINITY)return x;uint64_t a;memcpy(&a,&x,8);a+=(x>0?1:~0ull);memcpy(&x,&a,8);return x;}
struct I{double l,h;I():l(0),h(0){} I(int a):l(a),h(a){} I(double a,double b):l(a),h(b){} explicit operator bool()const{return l!=0||h!=0;}};
inline I operator+(I a,I b){if(!a)return b;if(!b)return a;return {down(a.l+b.l),up(a.h+b.h)};}
inline I operator*(I a,I b){if(!a||!b)return I();double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;return {down(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};}
inline I operator/(I a,int b){assert(b>0);if(!a)return a;return {down(a.l/b),up(a.h/b)};}
inline I& operator+=(I&a,I b){return a=a+b;}
inline I& operator*=(I&a,I b){return a=a*b;}
I readI(istream&in){long long l,h;in>>l>>h;assert(in && l<=h);if(l==0&&h==0)return I();return {down(ldexp((double)l,-62)),up(ldexp((double)h,-62))};}
using LD=I;
const int N=123; vector<array<int,3>> kv; map<array<int,3>,int> ix;
int neg[N]; LD v[N],dv[N],cl,bridge[4][N],cov[4][4][N];double tl,th; vector<pair<W,int>> opts[N][4];
using Map=unordered_map<U,LD>;
struct Coef{LD c;int m=0;};
using OMap=unordered_map<U,Coef>; unordered_map<U,OMap> A;
int rotation[48][N]; vector<array<int,3>> axperm;vector<int> signmask;
unordered_map<U,pair<U,U>> ccache; unsigned long long adds=0; U blocks=1,block=0;
U enc(W w,int bits=7){sort(w.begin(),w.end());U x=1;for(int i:w)x=(x<<bits)|i;return x;}
W dec(U x,int bits=7){W w;while(x>1){w.push_back(x&((1ull<<bits)-1));x>>=bits;}reverse(w.begin(),w.end());return w;}
U reflect(U x){U r=1;while(x>1){r=(r<<7)|neg[x&127];x>>=7;}return r;}
int fact(int n){int f=1;while(n>1)f*=n--;return f;}
int mult(const W&w){int m=fact(w.size());for(int i=0,j;i<(int)w.size();i=j){for(j=i+1;j<(int)w.size()&&w[j]==w[i];j++);m/=fact(j-i);}return m;}
int idx(array<int,3>k){auto i=ix.find(k);return i==ix.end()?-1:i->second;}
void conv(W w,W u,LD c,Map&P){if(w.empty()){P[enc(u)]+=c;return;}int i=w[0];w.erase(w.begin());W z=u;z.push_back(i);conv(w,z,c,P);for(int j=0;j<(int)w.size();j++)if(w[j]==neg[i]){W r=w;r.erase(r.begin()+j);conv(r,u,c*dv[i],P);}}
void applyC(W w,LD a,Map&Q){for(int j=0;j<(int)w.size();j++){int i=w[j];W r=w;r.erase(r.begin()+j);for(int rank:{1,3})for(int mask=0;mask<(1<<(int)r.size());mask++){int z=__builtin_popcount((unsigned)mask);if(z>rank)continue;auto tar=kv[i];W ext;LD c=a*(rank==1?cl:I(-1)/6)*fact(rank)/fact(rank-z);for(int l=0;l<(int)r.size();l++){if(mask>>l&1){for(int h=0;h<3;h++)tar[h]+=kv[r[l]][h];c*=v[r[l]];}else ext.push_back(r[l]);}int n=rank-z;if(n==0){if(tar==array<int,3>{0,0,0})Q[enc(ext)]+=c;continue;}int k=idx(tar);
 // Output sum can exceed physical cutoff for rank>=2; dynamically enumerate arbitrary momentum.
 if(n==1){if(k>=0){ext.push_back(k);Q[enc(ext)]+=c;}continue;}
 if(k>=0){for(auto&[u,m]:opts[k][n]){W e=ext;e.insert(e.end(),u.begin(),u.end());Q[enc(e)]+=c*m;}continue;}
 for(int p=0;p<N;p++){if(n==2){int j=idx({tar[0]-kv[p][0],tar[1]-kv[p][1],tar[2]-kv[p][2]});if(j>=p){W e=ext;e.push_back(p);e.push_back(j);Q[enc(e)]+=c*(p==j?1:2);}}else for(int j=p;j<N;j++){int l=idx({tar[0]-kv[p][0]-kv[j][0],tar[1]-kv[p][1]-kv[j][1],tar[2]-kv[p][2]-kv[j][2]});if(l>=j){W e=ext,u={p,j,l};e.insert(e.end(),u.begin(),u.end());Q[enc(e)]+=c*mult(u);}}}
 }}}
LD rc(int a,int b,bool herm){int s=a/N,i=a%N,u=b/N,j=b%N;if(herm?i!=j:neg[i]!=j)return 0;return cov[s][u][i];}
pair<U,U> statecanon(const W&w){U a=enc(w);auto z=ccache.find(a);if(z!=ccache.end())return z->second;U mn=~0ull,mask=0;for(int r=0;r<48;r++){W v;for(int i:w)v.push_back(rotation[r][i]);U k=enc(v);if(k<mn){mn=k;mask=1ull<<r;}else if(k==mn)mask|=1ull<<r;}if(ccache.size()>1200000)ccache.clear();ccache[a]={mn,mask};return {mn,mask};}
void orbitadd(const W&w,const W&u,LD c){
 auto [a,mask]=statecanon(w);U h=a;h^=h>>33;h*=0xff51afd7ed558ccdULL;h^=h>>33;if(h%blocks!=block)return;
 U mn=~0ull,m2=0;for(int r=0;r<48;r++)if(mask>>r&1){W v;for(int i:u)v.push_back(rotation[r][i%N]);U k=enc(v);if(k<mn){mn=k;m2=1ull<<r;}else if(k==mn)m2|=1ull<<r;}
 int cnt=__builtin_popcountll(m2);assert(cnt>0&&48%cnt==0);int m=48/cnt;
 // coefficients are orbit sums averaged over stabilizer, divide by base orbit size in norm.
 LD x=c/cnt;for(int r=0;r<48;r++)if(m2>>r&1){W z;for(int i:u)z.push_back((i/N)*N+rotation[r][i%N]);auto &v=A[enc(z,9)][a];if(!v.m)v.m=m;assert(v.m==m);v.c+=x;adds++;}
}
void pastmul(const W&past,int j,W w,W u,LD c){if(!c)return;if(j==(int)past.size()){orbitadd(w,u,c);return;}int a=past[j],s=a/N,i=a%N;LD f=c*bridge[s][i];W z=w;z.push_back(i);pastmul(past,j+1,z,u,f);for(int j0=0;j0<(int)w.size();j0++)if(w[j0]==neg[i]){z=w;z.erase(z.begin()+j0);pastmul(past,j+1,z,u,f*v[i]);}z=u;z.push_back(a);pastmul(past,j+1,w,z,c);for(int j0=0;j0<(int)u.size();j0++){LD p=rc(a,u[j0],false);if(p){z=u;z.erase(z.begin()+j0);pastmul(past,j+1,w,z,c*p);}}}
LD gram(W u,W w,bool herm=true){if(u.size()!=w.size())return 0;if(u.empty())return 1;int i=u[0];u.erase(u.begin());LD z=0;for(int j=0;j<(int)w.size();j++){LD c=rc(i,w[j],herm);if(c){W r=w;r.erase(r.begin()+j);z+=c*gram(u,r,herm);}}return z;}
LD wt(U a){W w=dec(a);LD x=fact(w.size())/mult(w);for(int i:w)x*=v[i];return x;}
int main(int argc,char**argv){if(argc!=2 && argc!=4)return 1;if(argc==4){blocks=stoull(argv[2]);block=stoull(argv[3]);if(!blocks||block>=blocks)return 1;}for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){int i=kv.size();kv.push_back({x,y,z});ix[kv.back()]=i;}
for(int k=0;k<N;k++){auto a=kv[k];neg[k]=idx({-a[0],-a[1],-a[2]});for(int i=0;i<N;i++){int j=idx({a[0]-kv[i][0],a[1]-kv[i][1],a[2]-kv[i][2]});if(j>=i){W w={i,j};opts[k][2].push_back({w,mult(w)});}for(j=i;j<N;j++){int l=idx({a[0]-kv[i][0]-kv[j][0],a[1]-kv[i][1]-kv[j][1],a[2]-kv[i][2]-kv[j][2]});if(l>=j){W w={i,j,l};opts[k][3].push_back({w,mult(w)});}}}}
array<int,3> pi={0,1,2};int rr=0;do{for(int sg=0;sg<8;sg++){axperm.push_back(pi);signmask.push_back(sg);for(int i=0;i<N;i++){array<int,3> q;for(int h=0;h<3;h++)q[h]=kv[i][pi[h]]*(sg>>h&1?1:-1);rotation[rr][i]=idx(q);assert(rotation[rr][i]>=0);}rr++;}}while(next_permutation(pi.begin(),pi.end()));assert(rr==48);
ifstream in(argv[1]);int groups;in>>groups>>tl>>th;cl=readI(in);for(int i=0;i<N;i++){v[i]=readI(in);dv[i]=readI(in);}for(int s=0;s<4;s++)for(int i=0;i<N;i++)bridge[s][i]=readI(in);for(int s=0;s<4;s++)for(int u=0;u<4;u++)for(int i=0;i<N;i++){cov[s][u][i]=readI(in);cov[s][u][i].l=max(0.,cov[s][u][i].l);}for(int g=0;g<groups;g++){int np,nw;in>>np>>nw;W p;for(int j=0;j<np;j++){int s,i;in>>s>>i;p.push_back(s*N+i);}Map P,Q;for(int j=0;j<nw;j++){int n;in>>n;LD c=readI(in);W w(n);for(int &i:w)in>>i;conv(w,{},c,P);}for(auto [w,c]:P)if(c)applyC(dec(w),c,Q);cerr<<"group "<<g+1<<"/"<<groups<<" P="<<P.size()<<" Q="<<Q.size()<<endl;for(auto [w,c]:Q)if(c)pastmul(p,0,dec(w),{},c);unsigned long long n=0;for(auto&[u,a]:A)n+=a.size();cerr<<"A "<<A.size()<<" "<<n<<" adds "<<adds<<endl;}
LD total=0;Map mass;ccache.clear();
 for(auto&[u,M]:A)for(auto&[w,J]:A){LD g=gram(dec(u,9),dec(w,9));if(!g)continue;const OMap *X=&M,*Y=&J;if(X->size()>Y->size())swap(X,Y);
 W res=dec(X==&M?u:w,9);for(int &i:res)i%=N;
 for(auto [a,c]:*X){auto b=Y->find(a);if(b==Y->end())continue;assert(c.m==b->second.m);LD z=c.c*b->second.c*g*wt(a)/c.m;total+=z;W full=dec(a);full.insert(full.end(),res.begin(),res.end());mass[enc(full)]+=z;}
 }
 LD real=total;cerr<<"orbit mass words "<<mass.size()<<endl;
 const int C=15625;static double hist[9][9][C];static unordered_map<U,double> tupleHist[9][4],rotTupleHist[9][4]; double masshi=0;unsigned long long count=0;
 auto code=[](array<int,3>p){assert(abs(p[0])<=12&&abs(p[1])<=12&&abs(p[2])<=12);return (p[0]+12)*625+(p[1]+12)*25+p[2]+12;};
 for(auto [a,m]:mass){W w=dec(a);int n=w.size();array<int,3> k={0,0,0};for(int i:w)for(int j=0;j<3;j++)k[j]+=kv[i][j];assert((k==array<int,3>{0,0,0}));assert(m.h>=0.);masshi=up(masshi+m.h);
   if(!m.h)continue;array<int,3> sub[256];sub[0]={0,0,0};double weight[5]={};for(int r=0;r<=n/2;r++)weight[r]=up(m.h/(2*(fact(n)/fact(r)/fact(n-r))));
   for(int b=0;b<(1<<n);b++){if(b){int j=__builtin_ctz((unsigned)b);sub[b]=sub[b&(b-1)];for(int h=0;h<3;h++)sub[b][h]+=kv[w[j]][h];}int r=__builtin_popcount((unsigned)b);
     if(r>0&&r<=3&&(r==1||(r==2&&idx(sub[b])>=0)||(r==3&&sub[b]==array<int,3>{0,0,0}))){W p;for(int j=0;j<n;j++)if(b>>j&1)p.push_back(w[j]);U k=enc(p);double mpart=up(m.h/(fact(n)/fact(r)/fact(n-r)));auto &d=tupleHist[n][r][k];d=up(d+mpart);}
     if(r>n/2)continue;auto q=sub[b];int c=code(q),d=code({-q[0],-q[1],-q[2]});hist[n][r][c]=up(hist[n][r][c]+weight[r]);hist[n][r][d]=up(hist[n][r][d]+weight[r]);count+=2;}}
 static double rotHist[9][9][C];for(int n=0;n<=8;n+=2)for(int r=0;r<=n/2;r++)for(int k=0;k<C;k++)if(hist[n][r][k]){
 array<int,3> p={k/625-12,(k/25)%25-12,k%25-12};double v=up(hist[n][r][k]/48);
 for(int j=0;j<48;j++){array<int,3> q;for(int d=0;d<3;d++)q[d]=p[axperm[j][d]]*(signmask[j]>>d&1?1:-1);int a=code(q);rotHist[n][r][a]=up(rotHist[n][r][a]+v);}}
for(int n=0;n<=8;n+=2)for(int r=1;r<=min(3,n);r++)for(auto [a,m]:tupleHist[n][r]){W w=dec(a);double v=up(m/48);for(int j=0;j<48;j++){W u;for(int i:w)u.push_back(rotation[j][i]);auto &b=rotTupleHist[n][r][enc(u)];b=up(b+v);}}
cout<<setprecision(17)<<"{\"scope\":\"outward full spatial orbit scalar momentum sector masses uniformly on time cell\",\"tlo\":"<<tl<<",\"thi\":"<<th<<",\"blocks\":"<<blocks<<",\"block\":"<<block<<",\"mass_words\":"<<mass.size()<<",\"mass_hi\":"<<masshi<<",\"real_square_hi\":"<<real.h<<",\"hist_additions\":"<<count<<",\"rows\":[";
 bool first=true;for(int n=0;n<=8;n+=2)for(int r=0;r<=n/2;r++){if(!first)cout<<",";first=false;cout<<"{\"rank\":"<<n<<",\"contract\":"<<r<<",\"hist\":[";bool ff=true;for(int k=0;k<C;k++)if(rotHist[n][r][k]){if(!ff)cout<<",";ff=false;cout<<"["<<k/625-12<<","<<(k/25)%25-12<<","<<k%25-12<<","<<rotHist[n][r][k]<<"]";}cout<<"]}";}cout<<"],\"tuple_rows\":[";first=true;for(int n=0;n<=8;n+=2)for(int r=1;r<=min(3,n);r++){if(!first)cout<<",";first=false;cout<<"{\"rank\":"<<n<<",\"contract\":"<<r<<",\"hist\":[";bool f=true;for(auto [a,m]:rotTupleHist[n][r]){if(!f)cout<<",";f=false;cout<<"["<<a<<","<<m<<"]";}cout<<"]}";}cout<<"]}"<<endl;
}
