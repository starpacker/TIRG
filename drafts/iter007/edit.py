s=open('integrate.cpp').read()
s=s[:s.index('constexpr int N=')] + '''constexpr int N=46,KMAX=36;
long long bins[KMAX+1][KMAX+1];
struct Calc{
 Poly main,d1,d2,rej[3];int k=0;
 I integral[KMAX+1];
 int counts[4]={};
 void panel(D x,D w){
  Poly a=main.shift(x,w),b=d1.shift(x,w),d=d2.shift(x,w);
  I l=b.range(),r=d.range(),bound=a.range()+negpart(l)+negpart(r);
  if(bound.h<-175){
   for(auto& v:integral)v=v+I(0x1p-207L,0x1p-207L)*w;
   counts[0]++;return;
  }
  bool smooth=(l.n<=0||l.h<=0)&&(r.n<=0||r.h<=0);
  if(l.h<=0)a=a+b;
  if(r.h<=0)a=a+d;
  Poly reject[3];I penalty(1);
  D rad=a.radius(4);
  for(int j=0;j<k;j++){
   reject[j]=rej[j].shift(x,w);
   I q=reject[j].range();
   if(q.n<=0){counts[3]++;return;}
   if(q.h>0)smooth=false;
   rad+=reject[j].radius(4);
  }
  if(!smooth||rad>8){
   if(w>0x1p-27L){
    panel(x-w*.5L,w*.5L);panel(x+w*.5L,w*.5L);return;
   }
   for(int j=0;j<k;j++)penalty=penalty*(I(1)-expon(negpart(reject[j].range())));
   I z=expon(bound)*(2*w)*penalty,t=I(x)+I(w,w);
   for(auto& v:integral){v=v+z;z=z*t;}
   counts[1]++;return;
  }
  I sums[KMAX+1];
  for(int mask=0;mask<(1<<k);mask++){
   Poly g=a;
   for(int j=0;j<k;j++)if(mask>>j&1)g=g+reject[j];
   I p[N+1];p[0]=I(1);
   for(int i=1;i<=N;i++){
    I v;
    for(int j=1;j<=min(i,6);j++)v=v+g[j]*p[i-j]*D(j);
    p[i]=v/D(i);
   }
   I z=expon(g[0])*(__builtin_parity(mask)?-2*w:2*w);
   for(int j=0;j<=KMAX;j++){
    I v;
    for(int i=j%2;i<=N;i+=2)v=v+p[i]/D(i+j+1);
    sums[j]=sums[j]+(v+I(0x1p-81L,0x1p-81L))*z;
   }
  }
  I X[KMAX+1],W[KMAX+1];X[0]=W[0]=I(1);
  for(int i=1;i<=KMAX;i++){X[i]=X[i-1]*x;W[i]=W[i-1]*w;}
  for(int j=0;j<=KMAX;j++){
   I sum;
   for(int i=0;i<=j;i++)sum=sum+X[j-i]*W[i]*sums[i]*D(bins[j][i]);
   integral[j]=integral[j]+sum;
  }
  counts[2]++;
 }
 void run(Poly*T,int count){
  k=count;
  d1=T[1]-T[0]+T[4]-T[5];d2=T[3]-T[2]+T[5]-T[6];
  main=T[0]+T[2];
  for(int h=0;h<k;h++){main=main+T[9+2*h];rej[h]=T[10+2*h];}
  I cost=T[0][0]-main[0]-negpart(d1[0])-negpart(d2[0]);
  assert(cost.h<500);
  main[0]=-negpart(d1[0])-negpart(d2[0]);
  panel(0,2);
 }
};
'''
open('integrate.cpp','w').write(s)
s=open('tensors.cpp').read()
s=s[:s.index(' D a=0;')]+''' D R=4;
 D b=u.radius(R);
 assert(b<90);
 if(b==0)return I(1);
 I p[37];p[0]=I(1);I result;
 for(int j=1;j<=35;j++){
  I v;
  for(int k=1;k<=min(3,j);k++)v=v+p[j-k]*u[k]*D(k);
  p[j]=v/D(j);result=result+p[j]*A[j];
 }
 D rr=2*expon(I(b)).h*0x1p-72L*A[36].h+0x1p-210L;
 assert(rr>=0);
 return I(1)+(result+I(rr,rr))*inv(A[0]+I(0,0x1p-215L));
}
''' +s[s.index('int main(){'):]
s=s[:s.index(' double row[')]+''' double row[241];int n=0;
 while(fread(row,8,241,stdin)==241){
  int count=int(row[2]-row[1]-1);
  assert(count>=0&&count<=3);
  Poly T[17],K[4]; int j=3;
  for(auto &p:T)for(I &v:p.a){v=I(row[j],row[j+1]);j+=2;assert(v.width()>=0);}
  for(int i=0;i<4;i++){
   K[i]=T[7+i/2]*D(1-2*(i%2));
   K[i][0]=I(0);
   assert(mag(K[i][1])<7&&mag(K[i][2])<.019L&&mag(K[i][3])<.0029L);
   for(int j=4;j<=6;j++)assert(mag(K[i][j])==0);
  }
  assert(mag(T[0][1])<110&&T[0][0].h<=0&&T[0][2].h<=-250);
  for(int i=3;i<7;i++)assert(mag(T[0][i])==0);
  assert(T[2][6].h<-.0000061L&&mag(T[2][5])<.00019L&&mag(T[2][4])<.099L&&mag(T[2][3])<2&&T[2][2].h<0&&mag(T[2][1])<200&&T[2][0].h<=0);
  Calc h{};h.run(T,count);
''' +s[s.index('  I Z[4]'):]
s=s.replace('0x1p-900L','0x1p-215L')
open('tensors.cpp','w').write(s)
