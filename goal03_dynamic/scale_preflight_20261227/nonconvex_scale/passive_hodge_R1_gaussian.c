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
int main(int argc,char**argv){
 normmain(argc,argv);hist();long double Qsum=0;for(int a=0;a<N;a++)Qsum+=1/q[a];cL=2.5L-Qsum/2;
 // precompute rank4 contraction tensor
 uint64_t count4=0,count6=0,count2=0;long double M[7]={0},U[7]={0},max[7]={0};
 for(int i=0;i<N;i++)for(int a=0;a<N;a++)for(int b=a;b<N;b++){
  int x=-k[i][0]-k[a][0]-k[b][0],y=-k[i][1]-k[a][1]-k[b][1],z=-k[i][2]-k[a][2]-k[b][2];
  if(getH(2,x,y,z)>0)D331[i][a][b]=d331(i,a,b);
 }
 fprintf(stderr,"precomputed D331\n");
 // top6: Jensen on symmetric r3/s3 coefficient, with exact B3 histogram
 for(int i=0;i<N;i++)for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int d=b;d<N;d++){
  int j=idx(-k[i][0]-k[a][0]-k[b][0]-k[d][0],-k[i][1]-k[a][1]-k[b][1]-k[d][1],-k[i][2]-k[a][2]-k[b][2]-k[d][2]);if(j<0)continue;
  int mul=a==d?1:(a==b||b==d?3:6);long double co=c3*F3(i,j,a,b,d),v=720.L*mul*getH(3,k[j][0],k[j][1],k[j][2])/(q[a]*q[b]*q[d]);M[6]+=v*co*co;U[6]+=v*sq(fabsl(co)+1e-10L);count6++;
 }
 fprintf(stderr,"top6 %llu\n",(unsigned long long)count6);
 // rank4 exact signed symmetric cross terms
 for(int a=0;a<N;a++)for(int b=a;b<N;b++)for(int c0=b;c0<N;c0++)for(int d=c0;d<N;d++){
  int i=idx(-k[a][0]-k[b][0]-k[c0][0]-k[d][0],-k[a][1]-k[b][1]-k[c0][1]-k[d][1],-k[a][2]-k[b][2]-k[c0][2]-k[d][2]);if(i<0)continue;
  int w[4]={a,b,c0,d};long double co=0;
  for(int u=0;u<4;u++){
   int rest[3],l=0;for(int j=0;j<4;j++)if(j!=u)rest[l++]=w[j];
   co+=cL*F3(i,w[u],rest[0],rest[1],rest[2])/4;
   int j=input(i,w[u]);if(j>=0)co+=c3*ff(i,j)/4;
  }
  for(int u=0;u<4;u++)for(int v=u+1;v<4;v++)co+=1.5L*D331[i][w[u]][w[v]];
  int mul=24,run=1;for(int j=1;j<4;j++){if(w[j]==w[j-1]){run++;mul/=run;}else run=1;}
  long double wt=24.L*mul/(q[a]*q[b]*q[c0]*q[d]);M[4]+=wt*co*co;U[4]+=wt*sq(fabsl(co)+1e-7L);count4++;if(fabsl(co)>max[4])max[4]=fabsl(co);
 }
 fprintf(stderr,"rank4 %llu\n",(unsigned long long)count4);
 // rank2 signed sum 11-k0, 31-k1, 13-k1, 33-k2.
 for(int a=0;a<N;a++)for(int b=a;b<N;b++){int i=input(a,b);if(i<0)continue;
  long double co=cL*(ff(i,a)+ff(i,b))/2+3*d311(i,a,b)+3*d131(i)+9*(d332(i,a,b)+d332(i,b,a));
  long double wt=(a==b?2.L:4.L)/(q[a]*q[b]);M[2]+=wt*co*co;U[2]+=wt*sq(fabsl(co)+1e-6L);count2++;if(fabsl(co)>max[2])max[2]=fabsl(co);
 }
 fprintf(stderr,"rank2 %llu\n",(unsigned long long)count2);
 int i=idx(0,0,0);long double r=0;for(int p=0;p<N;p++)r+=cL*ff(i,neg[p])/q[p];
 for(int a=0;a<N;a++)for(int b=0;b<N;b++)for(int c0=0;c0<N;c0++){
  int j=idx(-k[a][0]-k[b][0]-k[c0][0],-k[a][1]-k[b][1]-k[c0][1],-k[a][2]-k[b][2]-k[c0][2]);if(j>=0)r+=6*c3*F3(i,j,a,b,c0)/(q[a]*q[b]*q[c0]);
 }
 M[0]=r*r;U[0]=sq(fabsl(r)+1e-4L);
 long double sum=M[0]+M[2]+M[4]+M[6],bound=(U[0]+U[2]+U[4]+U[6])*1.000001L;
 long double m0=q[i],sup=expl(1.5L*sq(m0-1)-(m0-1)*Qsum/2+Qsum*Qsum/8);
 printf("{\"scope\":\"rank6 Jensen, lower signed Gaussian norm\",\"m0\":%.18Lg,\"count2\":%llu,\"count4\":%llu,\"count6\":%llu,\"rank0\":%.18Lg,\"rank2\":%.18Lg,\"rank4\":%.18Lg,\"rank6_jensen\":%.18Lg,\"upper_ranks\":[%.18Lg,%.18Lg,%.18Lg,%.18Lg],\"Gaussian_RMS_upper\":%.18Lg,\"passive_mu_RMS_upper\":%.18Lg,\"density_sup\":%.18Lg}\n",m0,(unsigned long long)count2,(unsigned long long)count4,(unsigned long long)count6,M[0],M[2],M[4],M[6],U[0],U[2],U[4],U[6],sqrtl(bound),sqrtl(bound*sup)*1.000001L,sup);
 return 0;
}
