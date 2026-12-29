#define PRESSURE_CHECK
#include "check.cpp"
// Polarized Gaussian square of the low-order vector Z. Includes all nonzero rows.
T c[124][124],traceE[124],dp[124][124],dv[124][124],wgt[124];
int diff[124][124];
int mode[32][32][32];
int idx(V p){return mode[p[0]+16][p[1]+16][p[2]+16];}
void prepare(){
 setup();
 for(int i=1;i<=123;i++){
   V x=v[i];mode[x[0]+16][x[1]+16][x[2]+16]=i;
   wgt[i]=T(1)/(dot(x,x)+2+9*(abs(x[0])+abs(x[1])+abs(x[2])));
 }
 for(int k=1;k<=123;k++)for(int i=1;i<=123;i++){
    int j=diff[k][i]=idx(v[k]-v[i]);
    if(j)c[k][i]=2*(m[k]-m[i])/(m[k]+m[i]+m[j]); // c(i,-k)
 }
 for(int k=1;k<=123;k++)for(int i=1;i<=123;i++){
    traceE[k]=traceE[k]+s[i]*c[k][diff[k][i]];
    int j=idx(v[k]+v[i]);
    dv[k][i]=2*(-dot(v[k],v[i])-21);
    if(j)dp[k][i]=dv[k][i]+m[k]*c[j][k]+m[i]*c[j][i];
 }
}
T kernel(int type,int a,int k,const int*x){
 // 0 E, 1 V, 2 T_3. Coefficients multiplied by their symmetric factorial.
 if(type==1)return dv[x[0]][x[1]];
 if(type==2){
    T y;
    for(int j=0;j<3;j++)
       y=y+c[k][diff[k][x[j]]]*dp[x[(j+1)%3]][x[(j+2)%3]];
    return y;
 }
 if(a==2)return traceE[k]+d*(c[k][x[0]]+c[k][x[1]]);
 T y;
 for(int j=0;j<4;j++)y=y+c[k][diff[k][x[j]]];
 return y;
}
struct Pair{
 T un,wt;
 void add(T t,int k){un=un+t;wt=wt+t*wgt[k];}
 void add(Pair p,T t=1){un=un+p.un*t;wt=wt+p.wt*t;}
};
void shared(Pair&sum,int l,int r,int a,int b,int*X,int*Y,int i,int j,int lo,V charge,T scale,int mult){
 // X and Y are signed physical legs, including already selected shared roots.
 // Common legs are sorted, accounting for their factorials directly.
 if(i==a){
    assert(j==b);
    int k=idx(charge);if(!k||k==z)return;
    sum.add(scale*kernel(l,a,k,X)*kernel(r,b,neg[k],Y),k);return;
 }
 for(int t=lo;t<=123;t++){
    int n=t==lo?mult+1:1;
    X[i]=t;Y[j]=neg[t];
    shared(sum,l,r,a,b,X,Y,i+1,j+1,t,charge+v[t],scale*s[t]/n,n);
 }
}
Pair priced(const Poly& F,int l,int r){
 Pair out;vector<int> degrees[3]={{2,4},{2},{3}};
 for(auto [key,coeff]:F){
    Roots x(key);int n=x.n;
    for(int i=0;i<n;i++)coeff=coeff*s[x.x[i]];
    // E^2 for zero-length external word, computed via the separate ledger in price.py.
    if(!n&&l==0&&r==0)continue;
    for(int a:degrees[l])for(int b:degrees[r]){
       int sharednum=(a+b-n)/2;
       assert((a+b-n)%2==0);
       if(sharednum<0||sharednum>min(a,b))continue;
       for(int mask=0;mask<(1<<n);mask++){
          if(__builtin_popcount(mask)!=a-sharednum)continue;
          int X[4],Y[4],i=0,j=0;V charge{};
          for(int t=0;t<n;t++){
              int h=neg[x.x[t]];
              if(mask>>t&1){X[i++]=h;charge=charge+v[h];}
              else Y[j++]=h;
          }
          assert(j==b-sharednum);
          Pair sub;
          shared(sub,l,r,a,b,X,Y,i,j,1,charge,1,0);
          out.add(sub,coeff);
       }
    }
 }
 cout<<l<<' '<<r<<" nkeys "<<F.size()<<" square "<<out.un<<" weighted "<<out.wt<<"\n";return out;
}
Poly product(const Poly&f,const Poly&g){
 Poly h;
 for(auto [x,c]:f)for(auto [y,d]:g)for(int j=0;j<48;j++){
   Roots w(y);Term t{w.n,{0},d/48};
   for(int s=0;s<w.n;s++)t.x[s]=lut[j][w.x[s]];
   mul(h,Roots(x),t,c);
 }
 return h;
}
int main(int argc,char**argv){
 assert(fegetround()==FE_TONEAREST&&argc==2);
 cout<<setprecision(15)<<unitbuf;
 prepare();
 Poly P,D,O;O[0]=1;
 for(auto x:load<Datum>("p"))P[x.w]=x.c;
 auto lo=load<Packed>("lo");
 auto coef=load<array<double,3>>(argv[1]);
 assert(lo.size()==11593&&coef.size()>=lo.size());
 for(int i=0;i<11593;i++){
   auto key=lo[i].w;
   if(degree(key)%2&&degree(key)<=3)D[key]=T(coef[i][0])-(P.count(key)?P.at(key):T(0));
 }
 Pair fee;
 auto PP=product(P,P);cout<<"gamma p^2 "<<PP[0]<<"\n";
 fee.add(priced(O,2,2));fee.add(priced(D,1,2),-2);
 fee.add(priced(P,0,2),-2);fee.add(priced(product(D,D),1,1));
 fee.add(priced(product(P,D),0,1),2);fee.add(priced(PP,0,0));
 cout<<"without gamma p^2 times gamma E^2 "<<fee.un<<" weighted "<<fee.wt<<"\n";
 assert(fee.un.h<4673 && fee.wt.h<107 && PP.at(0).h<76);
}
