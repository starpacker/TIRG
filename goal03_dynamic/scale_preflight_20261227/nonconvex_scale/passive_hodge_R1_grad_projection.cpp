#define main normmain
#include "passive_hodge_gaussian_norm.c"
#undef main
/* R1=-F1 C Gaussian norm: exact signed degrees 0,2,4,
   Jensen unsymmetrized upper for degree6. All momentum sums physical. */
static inline long double sq(long double x){return x*x;}
static long double H[4][S][S][S];
static long double D331[N][N][N];
static long double cL,c3=-1.L/6;
static inline long double ff(int i,int j){if(i==j)return 0;return i<j?f1[i][j]:-f1[j][i];}
static long double getH(int d,int a,int b,int c){if(abs(a)>12||abs(b)>12||abs(c)>12)return 0;return H[d][a+12][b+12][c+12];}
static void hist(){
 H[0][12][12][12]=1;
 for(int n=1;n<=3;n++)for(int a=-9;a<=9;a++)for(int b=-9;b<=9;b++)for(int c=-9;c<=9;c++){
  long double z=0;for(int i=0;i<N;i++)z+=getH(n-1,a-k[i][0],b-k[i][1],c-k[i][2])/q[i];H[n][a+12][b+12][c+12]=z;
 }
}
static long double d331(int i,int a,int b){
 int x=-k[i][0]-k[a][0]-k[b][0],y=-k[i][1]-k[a][1]-k[b][1],z=-k[i][2]-k[a][2]-k[b][2];
 long double s=0;for(int p=0;p<N;p++){int j=idx(x-k[p][0],y-k[p][1],z-k[p][2]);if(j>=0)s+=c3*F3(i,j,a,b,p)/q[p];}
 return s;
}
static long double d311(int i,int a,int b){
 long double s=0;for(int p=0;p<N;p++)s+=cL*F3(i,neg[p],a,b,p)/q[p];return s;
}
static long double d131(int i){
 long double s=0;for(int p=0;p<N;p++){int j=input(i,p);if(j>=0)s+=c3*ff(i,j)/q[p];}return s;
}
static long double d332(int i,int a,int b){
 long double s=0;for(int p=0;p<N;p++)for(int r=0;r<N;r++){
 int j=idx(k[b][0]-k[p][0]-k[r][0],k[b][1]-k[p][1]-k[r][1],k[b][2]-k[p][2]-k[r][2]);
 if(j>=0)s+=c3*F3(i,j,a,p,r)/(q[p]*q[r]);}
 return s;
}

#include <bits/stdc++.h>
#include <omp.h>
using namespace std;using U=uint64_t;
static int rot[48][N];
static vector<array<int,2>> pairbucket[13][13][13];
int ft(int n){int z=1;while(n>1)z*=n--;return z;}
int mult(vector<int>w){int z=ft(w.size());for(int i=0,j;i<(int)w.size();i=j){for(j=i+1;j<(int)w.size()&&w[j]==w[i];j++);z/=ft(j-i);}return z;}
bool canon(vector<int>w,int&m){U x=0;for(int i:w)x=x*N+i;U a[48];int c=0;for(int r=0;r<48;r++){vector<int>v;for(int i:w)v.push_back(rot[r][i]);sort(v.begin(),v.end());U y=0;for(int i:v)y=y*N+i;if(y<x)return false;a[c++]=y;}sort(a,a+c);m=unique(a,a+c)-a;return true;}
long double co2(int i,int a,int b){return -(cL*(ff(i,a)+ff(i,b))/2+3*d311(i,a,b)+3*d131(i)+9*(d332(i,a,b)+d332(i,b,a)));}
long double co4(int i,vector<int>w){long double co=0;for(int u=0;u<4;u++){int rest[3],l=0;for(int j=0;j<4;j++)if(j!=u)rest[l++]=w[j];co+=cL*F3(i,w[u],rest[0],rest[1],rest[2])/4;int j=input(i,w[u]);if(j>=0)co+=c3*ff(i,j)/4;}for(int u=0;u<4;u++)for(int v=u+1;v<4;v++)co+=1.5L*D331[i][w[u]][w[v]];return -co;}
struct Stats{long double oldm=0,res=0,h=0,upres=0,uph=0;unsigned long long raw=0,orb=0,multcount=0;void add(const Stats&s){oldm+=s.oldm;res+=s.res;h+=s.h;upres+=s.upres;uph+=s.uph;raw+=s.raw;orb+=s.orb;multcount+=s.multcount;}};
void process(vector<int>w,Stats&s){s.raw++;int m;if(!canon(w,m))return;s.orb++;s.multcount+=m;int n=w.size();long double W=0,T=0;vector<pair<long double,long double>> a;for(int j=0;j<n;j++){if(j&&w[j]==w[j-1])continue;vector<int>u=w;int i=w[j];u.erase(u.begin()+j);long double c=n==3?co2(i,u[0],u[1]):co4(i,u);long double wt=ft(n-1)*mult(u)*m;for(int k:u)wt/=q[k];a.push_back({wt,c});W+=wt;T+=wt*c;s.oldm+=wt*c*c;}
 long double g=T/W,err=n==3?1e-5L:1e-6L;for(auto [wt,c]:a){s.res+=wt*sq(c-g);s.upres+=wt*sq(fabsl(c-g)+err);}long double hw=ft(n)*mult(w)*m;for(int k:w)hw/=q[k];s.h+=hw*sq(g/n);s.uph+=hw*sq((fabsl(g)+err)/n);
}
int main(){char a0[]="norm",a1[]="1.75";char*aa[]={a0,a1};normmain(2,aa);hist();long double Qsum=0;for(int i=0;i<N;i++)Qsum+=1/q[i];cL=2.5L-Qsum/2;
 int p[3]={0,1,2};int r=0;do{for(int s=0;s<8;s++){for(int i=0;i<N;i++)rot[r][i]=idx((s&1?1:-1)*k[i][p[0]],(s&2?1:-1)*k[i][p[1]],(s&4?1:-1)*k[i][p[2]]);r++;}}while(next_permutation(p,p+3));
 for(int i=0;i<N;i++)for(int a=0;a<N;a++)for(int b=a;b<N;b++){int x=-k[i][0]-k[a][0]-k[b][0],y=-k[i][1]-k[a][1]-k[b][1],z=-k[i][2]-k[a][2]-k[b][2];if(getH(2,x,y,z)>0)D331[i][a][b]=d331(i,a,b);}
 Stats a3,a5;for(int a=0;a<N;a++)for(int b=a;b<N;b++){int c=input(a,b);if(c>=b)process({a,b,c},a3);}
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)pairbucket[k[a][0]+k[b][0]+6][k[a][1]+k[b][1]+6][k[a][2]+k[b][2]+6].push_back({a,b});
 for(int a=0;a<13;a++)for(int b=0;b<13;b++)for(int c=0;c<13;c++)sort(pairbucket[a][b][c].begin(),pairbucket[a][b][c].end(),[](auto a,auto b){return a[1]<b[1];});
 #pragma omp parallel for schedule(dynamic,1)
 for(int a=0;a<N;a++){Stats s;for(int b=a;b<N;b++)for(int c=b;c<N;c++){int x=-k[a][0]-k[b][0]-k[c][0],y=-k[a][1]-k[b][1]-k[c][1],z=-k[a][2]-k[b][2]-k[c][2];if(abs(x)>6||abs(y)>6||abs(z)>6)continue;for(auto p:pairbucket[x+6][y+6][z+6]){if(p[1]>a)break;process({p[0],p[1],a,b,c},s);}}
 #pragma omp critical
 {a5.add(s);}
 }
 assert(a3.raw==a3.multcount&&a5.raw==a5.multcount);
 auto print=[](Stats s,int n){cout<<setprecision(18)<<n<<" "<<s.raw<<" "<<s.orb<<" "<<s.oldm<<" "<<s.res<<" "<<s.upres*1.000001L<<" "<<s.h<<" "<<s.uph*1.000001L<<endl;};print(a3,2);print(a5,4);
}
