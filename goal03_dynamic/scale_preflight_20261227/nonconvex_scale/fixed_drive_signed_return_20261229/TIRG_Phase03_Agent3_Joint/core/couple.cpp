#define PRESSURE_CHECK
#include "check.cpp"
static Packed ten(U key){
 int a[10],l=0,fac=1,same=1;assert(key>>63);
 V sum{};
 for(int r=0;r<9;r++){int i=(key>>(7*(8-r)))&127;assert(i>0&&i<=123);
 a[r]=i;sum=sum+v[i];}
 a[9]=ids.at(V{}-sum);assert(a[9]>=a[8]);
 int stab=0,prev=-1;
 T product=1;
 for(int k=0;k<10;k++){
    int i=a[k];same=(i==prev?same+1:1);prev=i;fac*=same;l+=500*dot(v[i],v[i])+1250;
    product=product*s[i];
    if(k&&a[k-1]==i)continue;
    if(first[i]!=a[0])continue;
    for(int t:good[i]){
       int b[10];
       for(int r=0;r<10;r++)b[r]=lut[t][a[r]];
       sort(b,b+10);
       if(equal(b,b+10,a))stab++;
    }
 }
 assert(stab&&48%stab==0);
 return {key,fac*stab,l,product.h};
}
int main(){
 assert(fegetround()==FE_TONEAREST);cout<<setprecision(14)<<unitbuf;
 setup();
 auto phi=load<double>("a0");
 auto ids0=load<U>("acols");
 assert(phi.size()==ids0.size());
 for(size_t j=0;j<phi.size();j++){
    int n=degree(ids0[j]);assert(n%2==0 && n>=2&&n<=8 && isfinite(phi[j]));
 }
 Poly R,S;
 for(auto a:load<Datum>("dsource"))S[a.w]=a.c;
 for(auto a:load<Datum>("ddiv"))R[a.w]=a.c;
 ifstream lo("AL",ios::binary);Shift e;
 while(lo.read((char*)&e,sizeof e)){
    T v=interval(e.val,e.times)/300000000000000.*phi.at(e.col);
    if(degree(e.id)&1)S[e.id]=S[e.id]-v;
    else R[e.id]=R[e.id]+v;
 }
 assert(lo.eof()&&lo.gcount()==0);
 cout<<"residual counts "<<R.size()<<" "<<S.size()<<"\n";
 save("joint",S);S.clear();S.rehash(0);
 vector<Stats> q(6); Stats rem;T bcor;
 for(auto a:load<Datum>("bpoly"))if(a.w&&R.count(a.w))bcor=bcor+norm2(pack(a.w))*R.at(a.w)*a.c;
 cout<<"mean and centered b cross "<<R[0]<<" "<<bcor<<"\n";
 for(auto [k,x]:R)if(k){int d=degree(k);assert(d%2==0&&d<=8);auto y=pack(k);q[d/2].add(y,x);rem.add(y,x);}
 R.clear();R.rehash(0);
 for(int i=1;i<=4;i++)q[i].out("res n="+to_string(2*i));
 auto high=load<Extra>("AH");
 sort(high.begin(),high.end(),[](Extra a,Extra b){return a.id<b.id;});
 size_t count=0; T h2,hneg;
 Stats s9;
 for(size_t i=0;i<high.size();){
    U key=high[i].id;T w;
    do{auto a=high[i++];w=w+T(a.val)*phi.at(a.col);}while(i<high.size()&&high[i].id==key);
    w=w/1500;
    if(!(key>>63)){assert(degree(key)==9);s9.add(pack(key),w);continue;}
    Packed y=ten(key);
    T cn=T(0,w.u());T val=T(y.norm)*y.mass/48*cn*cn;
    h2=h2+val;hneg=hneg+val*500/y.lam;count++;
 }
 s9.out("source n=9");
 cout<<"decup "<<count<<" upper "<<root(h2)<<" negative "<<root(hneg)<<"\n";
 cout<<"pressure norm "<<root(rem.lo+rem.hi+h2)<<" Hminus "<<root(rem.en+hneg)<<"\n";
}
