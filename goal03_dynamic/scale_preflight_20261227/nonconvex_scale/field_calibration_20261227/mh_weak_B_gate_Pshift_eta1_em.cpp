#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <fstream>
#include <cassert>
#include <cfenv>
#include <limits>
using namespace std;
struct M {int x,y,z,K,vis;long double s,l;};
constexpr int n=123; M a[n]; int legal[19][19][19];
int ok3(int i,int j,int k){return legal[a[i].x+a[j].x+a[k].x+9][a[i].y+a[j].y+a[k].y+9][a[i].z+a[j].z+a[k].z+9];}
int main(int argc,char**argv){
 assert(numeric_limits<long double>::digits>=64&&fegetround()==FE_TONEAREST);
 // L=1/2-hQ or L=1-hQ or Q*(1-hQ)
 int mode=argc>1?atoi(argv[1]):0;bool eQ=mode==3;
 ifstream f("MH_LOCAL5_MODES.txt");int t;f>>t;assert(t==n);long double S=0;
 for(int i=0;i<n;i++){auto&m=a[i];f>>m.x>>m.y>>m.z>>m.K>>m.vis;m.s=5.L/(5*m.K+9);S+=m.s;m.l=(mode==0?.5L:1.L)-(m.K+1)/1000.L;if(mode==2)m.l*=m.K+1;assert(m.l>=0);legal[m.x+9][m.y+9][m.z+9]=(eQ?m.K+1:1);}
 long double v0=0,v2[3]{},v4[5]{};
 for(int i=0;i<n;i++)v0+=a[i].s*a[i].l*(eQ?a[i].K+1:1);v0*=S/2000;v0*=v0;
 for(int i=0;i<n;i++)for(int j=i;j<n;j++){
  long double c=S*(a[i].l*(eQ?a[j].K+1:1)+a[j].l*(eQ?a[i].K+1:1))/4000;
  for(int k=0;k<n;k++)if(ok3(i,j,k))c+=a[k].s*a[k].l*ok3(i,j,k)/2000;
  v2[a[i].vis+a[j].vis]+=2*c*c*a[i].s*a[j].s*(i==j?1:2);
 }
 for(int i=0;i<n;i++)for(int j=i;j<n;j++)for(int k=j;k<n;k++)for(int l=k;l<n;l++){
  long double c=(a[i].l*ok3(j,k,l)+a[j].l*ok3(i,k,l)+a[k].l*ok3(i,j,l)+a[l].l*ok3(i,j,k))/24000;
  int mult=24,r=1,p=i;for(int z:{j,k,l}){if(z==p){r++;mult/=r;}else r=1;p=z;}
  v4[a[i].vis+a[j].vis+a[k].vis+a[l].vis]+=24*c*c*a[i].s*a[j].s*a[k].s*a[l].s*mult;
 }
 cout<<setprecision(19)<<"{\"0\":["<<(double)(v0*(1+1e-8L))<<"],\"2\":[";for(int i=0;i<3;i++)cout<<(i?",":"")<<(double)(v2[i]*(1+1e-8L));cout<<"],\"4\":[";for(int i=0;i<5;i++)cout<<(i?",":"")<<(double)(v4[i]*(1+1e-8L));cout<<"]}"<<endl;
}
