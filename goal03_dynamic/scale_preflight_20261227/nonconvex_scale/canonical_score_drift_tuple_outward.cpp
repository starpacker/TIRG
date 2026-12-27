/* Exact integer raw coefficients and outward Wick norm of b_c·C_g at m=1.5.
   C_g=(m-1)X-Pi phi^3/6. Includes gauge constant -c and finite cutoff. */
#define main interval_program_main
#include "canonical_backward_interval_compact.cpp"
#undef main
using IM=unordered_map<U,long long>;
IM raw[6];Map Wk[6];int K0[N];unsigned long long terms=0;
LD covv(int i){return I(2)/(2*K0[i]+3);}
void addraw(W w,long long c){raw[w.size()][enc(w)]+=c;terms++;}
void lower(W w,W u,LD c){
 if(w.empty()){if(u.size()<5)Wk[u.size()][enc(u)]+=c;return;}
 int i=w[0];w.erase(w.begin());W a=u;a.push_back(i);lower(w,a,c);
 for(int j=0;j<(int)w.size();j++)if(w[j]==neg[i]){W z=w;z.erase(z.begin()+j);lower(z,u,c*v[i]);}
}
I square(I x){double l=x.l,h=x.h,lo=l<=0&&h>=0?0.:down(min(l*l,h*h)),hi=up(max(l*l,h*h));return {lo,hi};}
int main(int argc,char**argv){
 assert(fegetround()==FE_TONEAREST);
 for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){int i=kv.size();kv.push_back({x,y,z});ix[kv.back()]=i;K0[i]=9*(x*x+y*y+z*z);v[i]=covv(i);}
 for(int k=0;k<N;k++){auto a=kv[k];neg[k]=idx({-a[0],-a[1],-a[2]});for(int i=0;i<N;i++){int j=idx({a[0]-kv[i][0],a[1]-kv[i][1],a[2]-kv[i][2]});if(j>=i){W w={i,j};opts[k][2].push_back({w,mult(w)});}for(j=i;j<N;j++){int l=idx({a[0]-kv[i][0]-kv[j][0],a[1]-kv[i][1]-kv[j][1],a[2]-kv[i][2]-kv[j][2]});if(l>=j){W w={i,j,l};opts[k][3].push_back({w,mult(w)});}}}}
 int zero=idx({0,0,0});addraw({zero},-1236);for(auto&[u,m]:opts[zero][3])addraw(u,412LL*m);
 for(int k=0;k<N;k++)for(auto&[p,m]:opts[neg[k]][2]){
    long long a=5*(K0[p[0]]+K0[p[1]]-K0[k])-206;
    W z=p;z.push_back(k);addraw(z,3*a*m);
    for(auto&[u,n]:opts[k][3]){W z=p;z.insert(z.end(),u.begin(),u.end());addraw(z,-a*m*n);}
 }
 if(argc==2){
 ifstream in(argv[1]);int n;in>>n;for(int j=0;j<n;j++){vector<complex<long double>> X(N);long double a,b;for(auto &x:X){in>>a>>b;x={a,b};}complex<long double> val=0;for(int r:{1,3,5})for(auto [k,c]:raw[r])if(c){complex<long double> z=(long double)c/60;for(int i:dec(k))z*=X[i];val+=z;}cerr<<setprecision(17)<<"audit "<<j<<" "<<val.real()<<" "<<val.imag()<<endl;}}
 const int C=25*25*25; static double hist[6][6][C]; static unordered_map<U,double> tupleHist[6][4];
 auto hist_mass=[&](W w,I m){int n=w.size();for(int mask=0;mask<(1<<n);mask++){int r=__builtin_popcount((unsigned)mask);if((n==1||n==3)&&r>0){W p;for(int j=0;j<n;j++)if(mask>>j&1)p.push_back(w[j]);U k=enc(p);auto &v=tupleHist[n][r][k];v=up(v+up(m.h/(fact(n)/fact(r)/fact(n-r))));}if(r>n/2)continue;array<int,3> q={0,0,0};for(int j=0;j<n;j++)if(mask>>j&1)for(int h=0;h<3;h++)q[h]+=kv[w[j]][h];int p=(q[0]+12)*625+(q[1]+12)*25+(q[2]+12);hist[n][r][p]=up(hist[n][r][p]+up(m.h/(fact(n)/fact(r)/fact(n-r))));}};
 I s[6];for(int r:{1,3,5}){cerr<<"raw rank "<<r<<" words "<<raw[r].size()<<endl;for(auto [a,c]:raw[r])if(c){assert(abs(c)<(1LL<<30));I coeff=I((int)c)/60;W w=dec(a);lower(w,{},coeff);if(r==5){I m=square(coeff)*wt(a);s[5]+=m;hist_mass(w,m);}}}
 for(int r:{1,3})for(auto [a,c]:Wk[r])if(c){I m=square(c)*wt(a);s[r]+=m;hist_mass(dec(a),m);}
 I total=s[1]+s[3]+s[5];cout<<setprecision(18)<<"{\"scope\":\"outward momentum hist from outward drift covariance word masses\",\"rows\":[";
 bool first=true;for(int n:{1,3,5})for(int r=0;r<=n/2;r++){if(!first)cout<<",";first=false;cout<<"{\"rank\":"<<n<<",\"contract\":"<<r<<",\"hist\":[";bool ff=true;for(int k=0;k<C;k++)if(hist[n][r][k]){if(!ff)cout<<",";ff=false;cout<<"["<<k/625-12<<","<<(k/25)%25-12<<","<<k%25-12<<","<<hist[n][r][k]<<"]";}cout<<"]}";}cout<<"],\"tuple_rows\":[";first=true;for(int n:{1,3})for(int r=1;r<=n;r++){if(!first)cout<<",";first=false;cout<<"{\"rank\":"<<n<<",\"contract\":"<<r<<",\"hist\":[";bool f=true;for(auto [a,m]:tupleHist[n][r]){if(!f)cout<<",";f=false;cout<<"["<<a<<","<<m<<"]";}cout<<"]}";}cout<<"]}"<<endl;
}
