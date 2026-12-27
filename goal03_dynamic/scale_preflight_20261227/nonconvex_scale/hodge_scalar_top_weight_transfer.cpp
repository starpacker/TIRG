/* Exact-in-algebra top rank7 symmetrized residual norm, float arithmetic screen.
Meet sorted triple prefix and quadruple suffix, independent canonical orbit. */
#define HODGE_R1_NO_MAIN
#include "hodge_r1_scalar.cpp"
#include <omp.h>
static constexpr int MS=37;
static constexpr int NM=4;
static long double mm[NM]={2.0L,2.25L,2.5L,2.974L};
static long double vn[NM][N],dvn[NM][N];
static unordered_map<U,U> lowercanon[6];static unordered_map<U,int> lowermult[6];
struct Lower {unordered_map<U,long double> d[6];};
static vector<Lower> accum;
void addconv(const vector<int>&w,const vector<int>&u,long double c,int mi,Lower &L,bool crossed){
 if(w.empty()){if(!crossed)return;auto z=u;sort(z.begin(),z.end());U code=enc(z);auto it=lowercanon[z.size()].find(code);if(it==lowercanon[z.size()].end())abort();L.d[z.size()][it->second]+=c;return;}
 int i=w[0];vector<int>r(w.begin()+1,w.end()),z=u;z.push_back(i);addconv(r,z,c,mi,L,crossed);
 for(int j=0;j<(int)r.size();j++)if(i+r[j]==N-1){vector<int>a=r;a.erase(a.begin()+j);addconv(a,u,c*dvn[mi][i],mi,L,true);}
}

static vector<array<int,3>> tr[MS][MS][MS];
static inline int enc3(int x){return x+18;}
static inline bool valid(int x){return abs(x)<=18;}
static inline U e5(const array<int,5>&w){U a=0;for(int i:w)a=a*N+i;return a;}
static inline int m7(const array<int,7>&w){int z=5040;for(int i=0,j;i<7;i=j){for(j=i+1;j<7&&w[j]==w[i];j++);z/=fact(j-i);}return z;}
static inline bool canonical7(const array<int,7>&w,int &m){
 U x=0;for(int i:w)x=x*N+i;U a[48];int t=0;
 for(int r=0;r<48;r++){
  // quickly reject if any transformed input is smaller than first coordinate.
  array<int,7>z;int mn=N;for(int j=0;j<7;j++){z[j]=rot[r][w[j]];mn=min(mn,z[j]);}if(mn<w[0])return false;
  sort(z.begin(),z.end());U y=0;for(int i:z)y=y*N+i;if(y<x)return false;a[t++]=y;
 }
 sort(a,a+t);m=unique(a,a+t)-a;return true;
}
int main(int argc,char**argv){
 int n=0;for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){k[n]={x,y,z};ix[k[n]]=n;K[n]=9*(x*x+y*y+z*z);v[n]=1/(K[n]+1.75L);n++;}
 int p[3]={0,1,2};int r=0;do{for(int s=0;s<8;s++){for(int i=0;i<N;i++)rot[r][i]=idx({(s&1?1:-1)*k[i][p[0]],(s&2?1:-1)*k[i][p[1]],(s&4?1:-1)*k[i][p[2]]});r++;}}while(next_permutation(p,p+3));
 for(int mi=0;mi<NM;mi++)for(int i=0;i<N;i++){vn[mi][i]=1/(K[i]+mm[mi]);dvn[mi][i]=vn[mi][i]-v[i];}
 int nt=omp_get_max_threads();accum.resize(nt*NM);
 ifstream low("hodge_scalar_lower_residual_300.dat");int lr,lm;long double lc;vector<tuple<vector<int>,int,long double>> lowdata;
 while(low>>lr>>lm>>lc){vector<int>w(lr);for(int &i:w)low>>i;U k0=enc(w);lowermult[lr][k0]=lm;for(int r=0;r<48;r++){vector<int>u;for(int i:w)u.push_back(rot[r][i]);sort(u.begin(),u.end());lowercanon[lr][enc(u)]=k0;}lowdata.push_back({w,lm,lc});}
 unordered_map<U,double> coef;coef.reserve(600000);
 ifstream in(argc>1?argv[1]:"hodge_scalar_top_300.dat");int rank,m;long double c;
 while(in>>rank>>m>>c){vector<int>w(rank);for(int &i:w)in>>i;double a=(double)(c/(m*mult(w)));for(int r=0;r<48;r++){array<int,5>u;for(int j=0;j<5;j++)u[j]=rot[r][w[j]];sort(u.begin(),u.end());coef[e5(u)]=a;}}
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){int x=k[a][0]+k[b][0]+k[c][0],y=k[a][1]+k[b][1]+k[c][1],z=k[a][2]+k[b][2]+k[c][2];tr[enc3(x)][enc3(y)][enc3(z)].push_back({a,b,c});}
 for(int x=0;x<MS;x++)for(int y=0;y<MS;y++)for(int z=0;z<MS;z++)sort(tr[x][y][z].begin(),tr[x][y][z].end(),[](auto a,auto b){return a[2]<b[2];});
 long double total=0,hm1=0,hm2=0,topnew[NM]={0};unsigned long long raw=0,orb=0;auto start=chrono::steady_clock::now();
 #pragma omp parallel for schedule(dynamic,1) reduction(+:total,hm1,hm2,raw,orb,topnew[:NM])
 for(int a=0;a<N;a++){
  long double sub=0;unsigned long long nr=0,no=0;
  for(int b=a;b<N;b++)for(int c=b;c<N;c++)for(int d=c;d<N;d++){
   int x=-k[a][0]-k[b][0]-k[c][0]-k[d][0],y=-k[a][1]-k[b][1]-k[c][1]-k[d][1],z=-k[a][2]-k[b][2]-k[c][2]-k[d][2];if(!valid(x)||!valid(y)||!valid(z))continue;
   for(auto t:tr[enc3(x)][enc3(y)][enc3(z)]){if(t[2]>a)break;nr++;
    array<int,7>w={t[0],t[1],t[2],a,b,c,d};int mo;if(!canonical7(w,mo))continue;no++;
    long double s=0;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)for(int l=j+1;l<7;l++){
     // triple chosen as C output; derivative index is sum of these momenta.
     int u=idx({k[w[i]][0]+k[w[j]][0]+k[w[l]][0],k[w[i]][1]+k[w[j]][1]+k[w[l]][1],k[w[i]][2]+k[w[j]][2]+k[w[l]][2]});if(u<0)continue;
     array<int,5>ww;int q=0;for(int h=0;h<7;h++)if(h!=i&&h!=j&&h!=l)ww[q++]=w[h];ww[4]=u;sort(ww.begin(),ww.end());auto it=coef.find(e5(ww));if(it!=coef.end())s+=it->second;
    }
    s*=5.L/(6*35);long double wt=5040.L*m7(w)*mo;for(int i:w)wt*=v[i];sub+=wt*s*s;long double rate=0;for(int i:w)rate+=K[i]+1.75L;hm1+=wt*s*s/rate;hm2+=wt*s*s/(rate*rate);
    long double ca=s*m7(w)*mo/rate;vector<int>ww(w.begin(),w.end());
    bool pair=false;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(w[i]+w[j]==N-1)pair=true;
    for(int mi=0;mi<NM;mi++){
      long double nw=5040.L*m7(w)*mo,rn=0;for(int i:w){nw*=vn[mi][i];rn+=K[i]+mm[mi];}topnew[mi]+=nw*s*s*rn/(rate*rate);
      if(pair)addconv(ww,{},ca,mi,accum[omp_get_thread_num()*NM+mi],false);
    }
   }
  }
  total+=sub;raw+=nr;orb+=no;
  if(a%10==0)fprintf(stderr,"suffix %d raw %llu orbits %llu mass %.12Lg elapsed %.2f\n",a,nr,no,sub,chrono::duration<double>(chrono::steady_clock::now()-start).count());
 }
 for(int mi=0;mi<NM;mi++){
    Lower Z;for(int t=0;t<nt;t++)for(int r:{1,3,5})for(auto [u,c]:accum[t*NM+mi].d[r])Z.d[r][u]+=c;
    for(auto &[w,m,a]:lowdata){long double rate=0;for(int i:w)rate+=K[i]+1.75L;Z.d[w.size()][enc(w)]+=a/rate;addconv(w,{},a/rate,mi,Z,false);}
    long double lower=0;for(int r:{1,3,5})for(auto [u,c]:Z.d[r]){vector<int>w=dec(u,r);long double wt=fact(r)/((long double)mult(w)*lowermult[r][u]),rate=0;for(int i:w){wt*=vn[mi][i];rate+=K[i]+mm[mi];}lower+=rate*wt*c*c;}
    fprintf(stderr,"transfer mass %.6Lg top_grad2 %.18Lg low_grad2 %.18Lg total_grad %.18Lg\n",mm[mi],topnew[mi],lower,sqrtl(topnew[mi]+lower));
 }
 printf("{\"scope\":\"exact-in-algebra signed top rank7 covariance, float arithmetic not certified\",\"raw_words\":%llu,\"orbits\":%llu,\"rank7_mass\":%.18Lg,\"rank7_RMS\":%.18Lg,\"Hminus1\":%.18Lg,\"Hminus2\":%.18Lg,\"elapsed\":%.3f}\n",raw,orb,total,sqrtl(total),sqrtl(hm1),sqrtl(hm2),chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
