#define main static_reference
#include "source.cpp"
#undef main

// h^j times the integral on the unit j-simplex, including its volume.
T simplex(vector<T> rates){
 const int N=28;
 T h=T(1)/250;
 int j=int(rates.size())-1;
 T c[N+1]; c[0]=1;
 for(T r:rates){
    assert((r*h).h<2);
    for(int k=1;k<=N;k++)c[k]=c[k]-r*h*c[k-1];
 }
 T t=1;
 for(int k=1;k<=j;k++)t=t*h/k;
 T sum=t;
 for(int k=1;k<=N;k++){t=t/(j+k);sum=sum+t*c[k];}
 // Taylor remainder on [0,2] and volume times h^j <= 1.
 T tail=1;
 for(int k=1;k<=N+1;k++)tail=tail*2/k;
 return sum+T(-tail.h,tail.h);
}
int main(){
 // Run static_reference once in a fresh process. This initializes setup().
 static_reference();
 int leg[]={ids.at({1,0,0}),ids.at({-1,-1,0}),ids.at({-1,-1,0}),ids.at({1,2,0})};
 T f=m[leg[0]]+2*m[leg[1]],g=m[leg[3]],gap=simplex({f,g});
 assert(gap.l>(T(3274977)/1000000000).h&&gap.h<(T(3274978)/1000000000).l);
 Poly H,J,Y[2],N;
 ifstream in("anchor",ios::binary);
 Key key; T coeff;
 while(in.read((char*)&key,8)){in.read((char*)&coeff,sizeof coeff);assert(in);H[key]=coeff;}
 group_average=false;
 for(int i=0;i<4;i++){
   Roots a;for(int k=0;k<3;k++)if(k!=i&&i<3)a.add(leg[k]);
   for(auto b:B[leg[i]])mul(Y[i==3],a,b,1);
 }
 group_average=true;
 for(int arm:{0,1}){
   T sign=arm?-1:1;
   for(auto [key,c]:Y[arm]){
     Roots a(key);T rate;
     for(int i=0;i<a.n;i++)rate=rate+m[a.x[i]];
     T w=sign*c*simplex({f,g,rate})/gap;
     // Pair Y with dG or -Z with dF, applying delta_gamma by Wick creation.
     for(int k=arm?0:3;k<(arm?3:4);k++){
        int p=leg[k];
        Roots b;
        if(arm)for(int l=0;l<3;l++)if(k!=l)b.add(leg[l]);
        Poly temp;
        Term t{b.n,{},1};
        copy(b.x,b.x+b.n,t.x);
        group_average=false;mul(temp,a,t,1);group_average=true;
        for(auto [id,r]:temp){
          Roots u(id);
          for(auto v:B[p])mul(J,u,v,r*w);
          for(auto v:W[p])mul(H,u,v,T(0)-r*w);
          u.add(p);
          Key z=canonical(u);
          H[z]=H[z]-r*w*m[p];
        }
     }
   }
 }
 // Auxiliary true divergence of F dG - .475 d(FG).
 for(int i=0;i<4;i++){
    Roots a;for(int k=0;k<4;k++)if(k!=i)a.add(leg[k]);
    for(auto w:W[leg[i]])mul(N,a,w,T(i==3?21:-19)/40);
 }
 cout<<"gap "<<gap<<"\n";
 save("divergence",N,true);
 save("anchor",H);
 save("direct",J,true);
}
