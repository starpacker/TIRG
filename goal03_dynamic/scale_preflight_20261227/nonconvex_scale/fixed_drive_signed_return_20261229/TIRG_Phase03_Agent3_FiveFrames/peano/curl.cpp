#define main legacy
#include "source.cpp"
#undef main
T chi=T(9441)/100000,rho=T(9526)/1000;
void row(int a,int b,int n){
 Poly out;
 vector<int>f{a};if(n==3){f.push_back(b);f.push_back(b);}
 for(int i=1;i<=123;i++)for(int k:f)for(int j:f){
   if(!ids.count(v[k]-v[i])||!ids.count(v[j]-v[i]))continue;
   vector<int> h(6);
   int u=0;
   h[u++]=ids[v[k]-v[i]];
   h[u++]=ids[v[i]-v[j]];
   for(auto p:{k,-j}){
     bool skip=true;
     for(int a:f)if(skip&&a==abs(p))skip=false;else h[u++]=p>0?a:neg[a];
   }
   Poly q;q[0]=4*(m[i]-m[k])*(m[i]-m[j]);
   for(int l=0;l<u;l++){
     Poly r;
     for(auto [t,c]:q)mul(r,Roots(t),{1,{h[l]},1},c);
     q.swap(r);
   }
   for(auto [t,c]:q)out[t]=out[t]+c;
 }
 T mean=out[0],var;
 for(auto [k,c]:out){
   if(!k)continue;
   T v=c*c;int p=0,w=0;
   for(Key l=k;l;l/=128){
     int j=l%128;w=j==p?w+1:1;p=j;
     v=v*w*s[j];
   }
   var=var+v;
 }
 T h=root(var*chi),u=root(mean+h),z=root(root(mean*mean+2*mean*h+rho*var));
 assert(u.h<(n==1?64:20) && z.h<(n==1?69:38));
 cout<<"Omega adjoint gradient "<<n<<" mean "<<mean<<" var "<<var<<" L2 "<<u<<" L4 "<<z<<"\n";
}
int main(){
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
 assert(fegetround()==FE_TONEAREST);setup();group_average=false;
 cout<<setprecision(15);
 row(ids[{1,2,0}],0,1);
 row(ids[{1,0,0}],ids[{-1,-1,0}],3);
}
