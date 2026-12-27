/* Direct scalar Hodge residual r1=-C_H·grad h1 in comparison Wick basis.
Signed lower ranks exact algebra, rank7 Jensen upper, float screen. */
#define main h1main
#include "hodge_h1_orbit.cpp"
#undef main
#include <unordered_map>
#include <fstream>
#include <iostream>
#include <sstream>
#include <chrono>
using U=uint64_t;
unordered_map<U,U> cache[8];unordered_map<U,int> mus[8];unordered_map<U,long double> H1[8],R[8],HA[8],RA[8];
bool absMode=false; unsigned long long contributions=0,convcount=0;
long double v[N],dv[N];
U enc(const vector<int>&w){U x=0;for(auto i:w)x=x*N+i;return x;}
vector<int> dec(U x,int n){vector<int>w(n);for(int j=n-1;j>=0;j--){w[j]=x%N;x/=N;}return w;}
U canonical(vector<int>w){sort(w.begin(),w.end());int n=w.size();U x=enc(w);auto it=cache[n].find(x);if(it!=cache[n].end())return it->second;vector<U> a;for(int r=0;r<48;r++){vector<int> z;for(int i:w)z.push_back(rot[r][i]);sort(z.begin(),z.end());a.push_back(enc(z));}sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());for(U z:a)cache[n][z]=a[0];mus[n][a[0]]=a.size();return a[0];}
void conv(const vector<int>&w,const vector<int>&u,long double c){if(w.empty()){if(absMode)HA[u.size()][canonical(u)]+=fabsl(c);else H1[u.size()][canonical(u)]+=c;convcount++;return;}int i=w[0];vector<int> r(w.begin()+1,w.end()),z=u;z.push_back(i);conv(r,z,c);for(int j=0;j<(int)r.size();j++)if(r[j]==neg[i]){vector<int>a=r;a.erase(a.begin()+j);conv(a,u,c*dv[i]);}}
int mult(const vector<int>&w){int m=fact(w.size());for(int i=0,j;i<(int)w.size();i=j){for(j=i+1;j<(int)w.size()&&w[j]==w[i];j++);m/=fact(j-i);}return m;}
long double weight(const vector<int>&w){long double x=1;for(int i:w)x*=v[i];return x*fact(w.size())/mult(w);}
void addout(const vector<int>&ext,vector<int>u,long double c){int m=mult(u);u.insert(u.end(),ext.begin(),ext.end());if(absMode)RA[u.size()][canonical(u)]+=fabsl(c*m);else R[u.size()][canonical(u)]+=c*m;contributions++;}
void opts(array<int,3>tar,int r,const vector<int>&ext,long double c){
 if(r==0){if(tar==array<int,3>{0,0,0})addout(ext,{},c);return;}
 if(r==1){int i=idx(tar);if(i>=0)addout(ext,{i},c);return;}
 if(r==2){for(int i=0;i<N;i++){int j=idx({tar[0]-k[i][0],tar[1]-k[i][1],tar[2]-k[i][2]});if(j>=i)addout(ext,{i,j},c);}return;}
 if(r==3){for(int i=0;i<N;i++)for(int j=i;j<N;j++){int l=idx({tar[0]-k[i][0]-k[j][0],tar[1]-k[i][1]-k[j][1],tar[2]-k[i][2]-k[j][2]});if(l>=j)addout(ext,{i,j,l},c);}}
}
void apply(const vector<int>&w,long double a,long double cL){
 int n=w.size();for(int j=0;j<n;j++){int i=w[j];vector<int>rem=w;rem.erase(rem.begin()+j);for(int rank:{1,3}){long double c=rank==1?cL:-1.L/6;for(int mask=0;mask<(1<<(n-1));mask++){int z=__builtin_popcount((unsigned)mask);if(z>rank || n-1+rank-2*z>6)continue;array<int,3>tar=k[i];vector<int>ext;long double pref=c*a*fact(rank)/fact(rank-z);for(int l=0;l<n-1;l++)if(mask>>l&1){for(int h=0;h<3;h++)tar[h]+=k[rem[l]][h];pref*=v[rem[l]];}else ext.push_back(rem[l]);opts(tar,rank-z,ext,pref);}}}
}
#ifndef HODGE_R1_NO_MAIN
int main(){
 int n=0;for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(x*x+y*y+z*z<=9){k[n]={x,y,z};ix[k[n]]=n;K[n]=9*(x*x+y*y+z*z);q[n]=K[n]+2.974L;v[n]=1/(K[n]+1.75L);dv[n]=v[n]-1/q[n];n++;}
 for(int i=0;i<N;i++)neg[i]=idx({-k[i][0],-k[i][1],-k[i][2]});
 int p[3]={0,1,2};int r=0;do{for(int s=0;s<8;s++){for(int i=0;i<N;i++)rot[r][i]=idx({(s&1?1:-1)*k[i][p[0]],(s&2?1:-1)*k[i][p[1]],(s&4?1:-1)*k[i][p[2]]});r++;}}while(next_permutation(p,p+3));
 ifstream in("canonical_psi1_interval.dat");int rank,m;long double lo,hi;while(in>>rank>>m>>lo>>hi){vector<int>w(rank);for(int &i:w)in>>i;conv(w,{},(lo+hi)/2.e32L);absMode=true;conv(w,{},max(fabsl(lo),fabsl(hi))/1.e32L+1e-30L);absMode=false;}
 long double vs=0;for(int i=0;i<N;i++)vs+=v[i];long double cL=1.974L-vs/2;
 long double hist3[N]={0};for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int l=0;l<N;l++){int z=idx({k[i][0]+k[j][0]+k[l][0],k[i][1]+k[j][1]+k[l][1],k[i][2]+k[j][2]+k[l][2]});if(z>=0)hist3[z]+=v[i]*v[j]*v[l];}
 long double top=0,topupper=0;int cnt=0;for(int rank:{0,2,4,6}){long double nm=0;for(auto [code,a]:H1[rank]){vector<int>w=dec(code,rank);int m=mus[rank][code];nm+=a*a*weight(w)/m;apply(w,a,cL);absMode=true;apply(w,HA[rank][code],cL);absMode=false;if(rank==6){long double h=a/(m*mult(w));for(int j=0;j<rank;j++){if(j>0&&w[j]==w[j-1])continue;int z=w[j];vector<int>u=w;u.erase(u.begin()+j);long double wt=1;for(int i:u)wt*=v[i];top+=fact(8)*m*mult(u)*wt*hist3[z]*h*h;long double ha=(fabsl(a)+1e-7L*HA[rank][code])/(m*mult(w));topupper+=fact(8)*m*mult(u)*wt*hist3[z]*ha*ha;} }if(++cnt%1000==0)fprintf(stderr,"applied %d, output %zu\n",cnt,R[6].size());}
 fprintf(stderr,"h1 rank%d %zu mass %.18Lg\n",rank,H1[rank].size(),nm);}
 FILE*out=fopen("canonical_Cpsi1_lower_outward.dat","w");long double ub=0;for(int rank:{0,2,4,6}){long double nm=0,up=0;for(auto [code,a]:R[rank]){vector<int>w=dec(code,rank);int m=mus[rank][code];nm+=a*a*weight(w)/m;up+=powl(fabsl(a)+1e-7L*RA[rank][code],2)*weight(w)/m;fprintf(out,"%d %d %.21Lg",rank,m,a);for(int i:w)fprintf(out," %d",i);fprintf(out,"\n");}for(auto [code,a]:RA[rank])if(!R[rank].count(code)){auto w=dec(code,rank);up+=powl(1e-7L*a,2)*weight(w)/mus[rank][code];}ub+=up;fprintf(stderr,"r1 rank%d %zu mass %.18Lg upper %.18Lg\n",rank,R[rank].size(),nm,up);}fclose(out);fprintf(stderr,"rank8 Jensen squared %.18Lg upper %.18Lg\n",top,topupper);fprintf(stderr,"contributions %llu conversion %llu\n",contributions,convcount);printf("{\"scope\":\"conservative coefficient arithmetic allowances, scalar Cpsi1 Gaussian upper\",\"contributions\":%llu,\"convcount\":%llu,\"Gaussian_square_upper\":%.18Lg,\"Gaussian_RMS_upper\":%.18Lg}\n",contributions,convcount,(ub+topupper)*1.000001L,sqrtl((ub+topupper)*1.000001L));return 0;
}

#endif
