/* Signed symmetric top-rank R1 covariance under m=1.75; orbital complete enumeration.
   Same analytic h0+h1 trial. Outward arithmetic allowance inherited from population R1 proof. */
#define main normmain
#include "passive_hodge_gaussian_norm.c"
#undef main
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
static int rot[48][N],minrot[N];
static vector<array<int,3>> tr[19][19][19];
using U=uint64_t;
int fact6(int n){int z=1;while(n>1)z*=n--;return z;}
int mult6(const array<int,6>&w){int z=720;for(int i=0,j;i<6;i=j){for(j=i+1;j<6&&w[j]==w[i];j++);z/=fact6(j-i);}return z;}
bool canon6(const array<int,6>&w,int&m){U x=0;for(int i:w)x=x*N+i;U a[48];int count=0;for(int r=0;r<48;r++){array<int,6>z;int mn=N;for(int j=0;j<6;j++){z[j]=rot[r][w[j]];mn=min(mn,z[j]);}if(mn<w[0])return false;sort(z.begin(),z.end());U y=0;for(int i:z)y=y*N+i;if(y<x)return false;a[count++]=y;}sort(a,a+count);m=unique(a,a+count)-a;return true;}
int main(){
 char a0[]="norm",a1[]="1.75";char* aa[]={a0,a1};normmain(2,aa);
 int p[3]={0,1,2};int r=0;do{for(int s=0;s<8;s++){for(int i=0;i<N;i++)rot[r][i]=idx((s&1?1:-1)*k[i][p[0]],(s&2?1:-1)*k[i][p[1]],(s&4?1:-1)*k[i][p[2]]);r++;}}while(next_permutation(p,p+3));for(int i=0;i<N;i++){minrot[i]=N;for(r=0;r<48;r++)minrot[i]=min(minrot[i],rot[r][i]);}
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c=b;c<N;c++){int x=k[a][0]+k[b][0]+k[c][0],y=k[a][1]+k[b][1]+k[c][1],z=k[a][2]+k[b][2]+k[c][2];tr[x+9][y+9][z+9].push_back({a,b,c});}
 for(int x=0;x<19;x++)for(int y=0;y<19;y++)for(int z=0;z<19;z++)sort(tr[x][y][z].begin(),tr[x][y][z].end(),[](auto a,auto b){return a[2]<b[2];});
 long double total=0,upper=0;unsigned long long raw=0,orb=0,orbMult=0;auto start=chrono::steady_clock::now();
 #pragma omp parallel for schedule(dynamic,1) reduction(+:total,upper,raw,orb,orbMult)
 for(int a=0;a<N;a++){
   unsigned long long nr=0,no=0,nm=0;long double sub=0,up=0;
   for(int b=a;b<N;b++)for(int c=b;c<N;c++){
      int x=k[a][0]+k[b][0]+k[c][0],y=k[a][1]+k[b][1]+k[c][1],z=k[a][2]+k[b][2]+k[c][2];
      for(int i=0;i<N;i++){int sx=-k[i][0]-x,sy=-k[i][1]-y,sz=-k[i][2]-z;if(abs(sx)>9||abs(sy)>9||abs(sz)>9)continue;
        for(auto t:tr[sx+9][sy+9][sz+9]){if(t[2]>a)break;nr++;if(minrot[t[0]]!=t[0])continue;
          array<int,6>w={t[0],t[1],t[2],a,b,c};int mo;if(!canon6(w,mo))continue;no++;nm+=mo;
          long double sum=0;
          for(int u=0;u<6;u++)for(int v=u+1;v<6;v++)for(int l=v+1;l<6;l++){
             int x=-k[i][0]-k[w[u]][0]-k[w[v]][0]-k[w[l]][0],y=-k[i][1]-k[w[u]][1]-k[w[v]][1]-k[w[l]][1],z=-k[i][2]-k[w[u]][2]-k[w[v]][2]-k[w[l]][2];int j=idx(x,y,z);if(j>=0)sum+=F3(i,j,w[u],w[v],w[l]);
          }
          long double co=-sum/120.L,wt=720.L*mult6(w)*mo;for(int j:w)wt/=q[j];
          sub+=wt*co*co;up+=wt*powl(fabsl(co)+1e-10L,2);
        }
      }
   }
   raw+=nr;orb+=no;orbMult+=nm;total+=sub;upper+=up;
   if(a%10==0)fprintf(stderr,"suffix %d raw %llu orbits %llu mass %.12Lg elapsed %.2f\n",a,nr,no,sub,chrono::duration<double>(chrono::steady_clock::now()-start).count());
 }
 assert(raw==orbMult);
 printf("{\"scope\":\"complete signed symmetric rank6 Gaussian covariance with prior coefficient padding\",\"raw_words\":%llu,\"orbits\":%llu,\"orbit_multiplicity_sum\":%llu,\"rank6_mass\":%.18Lg,\"rank6_upper\":%.18Lg,\"old_jensen_upper\":0.03310234,\"elapsed\":%.3f}\n",raw,orb,orbMult,total,upper*1.000001L,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
