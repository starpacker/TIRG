/* Complete Gaussian L2 Frobenius norm of first correction F1, physical R3.
   qH=K+3.5, comparison q=K+m0. Coefficient absolute error allowances
   deliberately conservative; sums positive with upward margin. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#define N 123
#define S 25
static int k[N][3],K[N],mp[S][S][S],neg[N],sum2[N][N];
static long double qh[N],q[N],f[N][N],W2[N][N],f1[N][N];
static int idx(int a,int b,int c){if(abs(a)>12||abs(b)>12||abs(c)>12)return -1;return mp[a+12][b+12][c+12];}
static int input(int i,int j){return idx(-k[i][0]-k[j][0],-k[i][1]-k[j][1],-k[i][2]-k[j][2]);}
static inline long double W4(int i,int a,int b,int c,int d){
    int j0=input(i,a),j1=input(i,b),j2=input(i,c),j3=input(i,d);
    long double z=0;if(j0>=0)z+=f[i][j0];if(j1>=0)z+=f[i][j1];if(j2>=0)z+=f[i][j2];if(j3>=0)z+=f[i][j3];
    return z/(24*(qh[i]+qh[a]+qh[b]+qh[c]+qh[d]));
}
static inline long double F3(int i,int j,int a,int b,int d){return 4*(W4(j,i,a,b,d)-W4(i,j,a,b,d));}
int main(int argc,char**argv){
 double m0=argc>1?atof(argv[1]):1.5;
 for(int a=0;a<S;a++)for(int b=0;b<S;b++)for(int c=0;c<S;c++)mp[a][b][c]=-1;
 int n=0;for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int c=-3;c<=3;c++)if(a*a+b*b+c*c<=9){k[n][0]=a;k[n][1]=b;k[n][2]=c;K[n]=9*(a*a+b*b+c*c);q[n]=K[n]+m0;qh[n]=K[n]+3.5;mp[a+12][b+12][c+12]=n++;}
 if(n!=N||LDBL_MANT_DIG<53)return 2;
 for(int i=0;i<N;i++){neg[i]=idx(-k[i][0],-k[i][1],-k[i][2]);for(int j=0;j<N;j++){
   int z=input(i,j);sum2[i][j]=z;
   if(z>=0){long double Bi=(K[j]+K[z]-K[i])/2.L,Bj=(K[i]+K[z]-K[j])/2.L;f[i][j]=-2*(Bi-Bj)/(qh[i]+qh[j]+qh[z]);}
 }}
 long double maxw2=0;
 for(int a=0;a<N;a++)for(int b=0;b<N;b++){int i=sum2[a][b];if(i<0)continue;long double z=-2.5L*(f[i][a]+f[i][b])/2;for(int p=0;p<N;p++)z+=12*W4(i,a,b,p,neg[p]);W2[a][b]=z/(qh[i]+qh[a]+qh[b]);if(fabsl(W2[a][b])>maxw2)maxw2=fabsl(W2[a][b]);}
 long double M1=0,M3=0,U1=0,U3=0,maxf3=0,maxf1=0;uint64_t words=0;
 // symmetric real complex representation: full HS squared sum over i,j and complex Fourier basis. skew => i<j times2.
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int a=sum2[i][j];if(a<0)continue;long double z=2*(W2[i][a]-W2[j][a]);
  for(int p=0;p<N;p++)z+=3*F3(i,j,a,p,neg[p])/q[p];
  f1[i][j]=z;long double v=2/q[a];M1+=v*z*z;U1+=v*powl(fabsl(z)+1e-8L,2);if(fabsl(z)>maxf1)maxf1=fabsl(z);
 }
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
  int x=-k[i][0]-k[j][0],y=-k[i][1]-k[j][1],z=-k[i][2]-k[j][2];
  for(int a=0;a<N;a++)for(int b=a;b<N;b++){
    int d=idx(x-k[a][0]-k[b][0],y-k[a][1]-k[b][1],z-k[a][2]-k[b][2]);if(d<b)continue;
    int mult=a==d?1:((a==b||b==d)?3:6);
    long double co=F3(i,j,a,b,d),v=12.L*mult/(q[a]*q[b]*q[d]);M3+=v*co*co;U3+=v*powl(fabsl(co)+1e-10L,2);words++;
    if(fabsl(co)>maxf3)maxf3=fabsl(co);
  }
 }
 long double Qsum=0,C1=0,C3=0;for(int i=0;i<N;i++)Qsum+=1/q[i];long double cc=2.5L-Qsum/2;C1=cc*cc*Qsum;
 for(int a=0;a<N;a++)for(int b=0;b<N;b++)for(int d=0;d<N;d++){int j=idx(k[a][0]+k[b][0]+k[d][0],k[a][1]+k[b][1]+k[d][1],k[a][2]+k[b][2]+k[d][2]);if(j>=0)C3+=1/(6*q[a]*q[b]*q[d]);}
 // component Hypercontractivity separately: L4 rank1 <= sqrt3 L2; rank3 <= 3^1.5 L2.
 long double F4=sqrtl(3*U1*1.000001L)+sqrtl(27*U3*1.000001L);
 long double C4=sqrtl(3*C1*1.000001L)+sqrtl(27*C3*1.000001L);
 long double sup=expl(1.5L*powl(m0-1,2)-(m0-1)*Qsum/2+Qsum*Qsum/8);
 printf("{\"m0\":%.17g,\"mantissa\":%d,\"words\":%llu,\"F1_rank1_mass\":%.18Lg,\"F1_rank3_mass\":%.18Lg,\"F1_rank1_ub\":%.18Lg,\"F1_rank3_ub\":%.18Lg,\"max_W2\":%.18Lg,\"max_F1\":%.18Lg,\"max_F3\":%.18Lg,\"C_rank1_mass\":%.18Lg,\"C_rank3_mass\":%.18Lg,\"F_L4_bound\":%.18Lg,\"C_L4_bound\":%.18Lg,\"density_sup_bound\":%.18Lg,\"mu_R1_L2_upper_crude\":%.18Lg}\n",m0,LDBL_MANT_DIG,(unsigned long long)words,M1,M3,U1*1.000001L,U3*1.000001L,maxw2,maxf1,maxf3,C1,C3,F4,C4,sup,F4*C4*sqrtl(sup)*1.000001L);
 return 0;
}
