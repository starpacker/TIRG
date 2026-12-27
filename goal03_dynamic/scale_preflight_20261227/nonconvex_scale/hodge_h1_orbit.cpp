/* Direct Wick scalar h1 - exact-in-algebra coefficient formula, float screen. */
#include <algorithm>
#include <array>
#include <cstdio>
#include <vector>
#include <cmath>
#include <map>
#include <set>
using namespace std;
constexpr int N=123;
array<int,3> k[N];int K[N],rot[48][N],neg[N];map<array<int,3>,int> ix;long double q[N],f[N][N],r2extra[N],r0=0,cL=0;
int idx(array<int,3> a){auto it=ix.find(a);return it==ix.end()?-1:it->second;}
int rem(int i,int j){return idx({-k[i][0]-k[j][0],-k[i][1]-k[j][1],-k[i][2]-k[j][2]});}
int fact(int x){int z=1;while(x>1)z*=x--;return z;}
bool canon(const vector<int>&w,int &multip){
 set<vector<int>> all;
 for(int r=0;r<48;r++){vector<int> a;for(int i:w)a.push_back(rot[r][i]);sort(a.begin(),a.end());if(a<w)return false;all.insert(a);}
 multip=all.size();return true;
}
long double coeff(const vector<int>&w){
 long double rate=0,c=0;for(int i:w)rate+=q[i];int n=w.size();
 for(int j=0;j<n;j++){if(j && w[j]==w[j-1])continue;int i=w[j];vector<int> v=w;v.erase(v.begin()+j);long double R=0;int m=fact(n-1);
   for(int a=0,b;a<(int)v.size();a=b){for(b=a+1;b<(int)v.size()&&v[b]==v[a];b++);m/=fact(b-a);}
   if(n==1)R=r0;
   if(n==3)R=-cL*(f[i][v[0]]+f[i][v[1]])/2+r2extra[i];
   if(n==5){for(int a:v){int j0=rem(i,a);if(j0>=0)R+=f[i][j0];}R/=24;}
   c+=q[i]*m*R/rate;
 }
 return c;
}
FILE* out; unsigned long long cnt[6]={0},rawcount[6]={0};
void visit(vector<int>&w,int n,int lo,array<int,3>sum){
 if((int)w.size()==n-1){int j=idx({-sum[0],-sum[1],-sum[2]});if(j<lo)return;w.push_back(j);rawcount[n]++;int m=0;if(canon(w,m)){long double z=coeff(w)*m; if(fabsl(z)>1e-30L){fprintf(out,"%d %d %.21Lg",n,m,z);for(int a:w)fprintf(out," %d",a);fprintf(out,"\n");cnt[n]++;}}w.pop_back();return;}
 for(int j=lo;j<N;j++){w.push_back(j);visit(w,n,j,{sum[0]+k[j][0],sum[1]+k[j][1],sum[2]+k[j][2]});w.pop_back();}
}
int main(){int n=0;for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){k[n]={x,y,z};ix[k[n]]=n;K[n]=9*(x*x+y*y+z*z);q[n]=K[n]+3.5L;n++;}
 if(n!=N)return 2;for(int i=0;i<N;i++)neg[i]=idx({-k[i][0],-k[i][1],-k[i][2]});
 int p[3]={0,1,2};int r=0;do{for(int s=0;s<8;s++){for(int i=0;i<N;i++)rot[r][i]=idx({(s&1?1:-1)*k[i][p[0]],(s&2?1:-1)*k[i][p[1]],(s&4?1:-1)*k[i][p[2]]});r++;}}while(next_permutation(p,p+3));
 long double vs=0;for(int i=0;i<N;i++)vs+=1/q[i];cL=2.5L-vs/2;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){int z=rem(i,j);if(z>=0){long double bi=(K[j]+K[z]-K[i])/2.L,bj=(K[i]+K[z]-K[j])/2.L;f[i][j]=-2*(bi-bj)/(q[i]+q[j]+q[z]);}}
 for(int i=0;i<N;i++)for(int z=0;z<N;z++){int j=rem(i,z);if(j>=0)r2extra[i]+=f[i][j]/(2*q[z]);}
 int i0=idx({0,0,0});for(int j=0;j<N;j++)r0-=cL*f[i0][j]/q[j];
 fprintf(stderr,"cL %.15Lg r0 %.15Lg\n",cL,r0);
 out=fopen("hodge_h1_orbit.dat","w");vector<int>w;
 for(int n:{1,3,5}){visit(w,n,0,{0,0,0});fprintf(stderr,"rank%d raw %llu orbit %llu\n",n,rawcount[n],cnt[n]);}
 fclose(out);return 0;
}
