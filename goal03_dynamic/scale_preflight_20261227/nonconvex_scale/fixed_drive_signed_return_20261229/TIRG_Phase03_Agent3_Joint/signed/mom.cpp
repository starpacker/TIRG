#define main current_main
#include "source.cpp"
#undef main
// Triple and quadratic Wick jumps. No cubic group averaging on charged words.
struct Second {
    Key key; double l,h; int mid;
    bool operator<(const Second& b)const{return key<b.key;}
};
int energy(Key key){
    int n=0;
    while(key){int i=key%128;n+=dot(v[i],v[i])/9;key/=128;}
    return n;
}
T normsq(Key key){
    int prev=-1,n=0;T a=1;
    while(key){int i=key%128;if(i==prev)n++;else n=1;
        prev=i;a=a*n*s[i];key/=128;}
    return a;
}
int encode(Key key){
    int l=Roots(key).n;
    return l*100+energy(key);
}
using Gram=array<array<T,7>,7>;
map<int,Gram> G;
void add(Key key,array<T,7> x){
    auto& row=G[encode(key)];
    T q=normsq(key);
    for(int i=0;i<7;i++)for(int j=0;j<=i;j++)
      row[i][j]=row[i][j]+q*x[i]*x[j];
}
void jump(Poly& t, Key k,T c,int b){
    Roots w(k);
    for(int i=0;i<w.n;i++){
        Roots r;
        for(int j=0;j<w.n;j++)if(i!=j)r.add(w.x[j]);
        for(auto &p:(b?B:W)[w.x[i]])mul(t,r,p,b?c:T(0)-c);
    }
}
void run(int arm,Key input){
  T pow[900][5];
  for(int m=0;m<900;m++){
    T h=(T(9*(m%100))+2.5*(m/100)-120)/100;
    pow[m][0]=1;
    for(int i=1;i<=4;i++)pow[m][i]=pow[m][i-1]*h;
  }
  Poly one[2];for(int k:{0,1})jump(one[k],input,1,k);
  for(int j=0;j<=2;j++){
    G.clear();
    vector<Second> d;
    if(j==0)d.push_back({input,1.,1.,-1});
    if(j<=1)for(auto [key,c]:one[j])d.push_back({key,c.l,c.h,-2});
    Poly p;
    for(int b:{0,1})if(j-b>=0&&j-b<=1)for(auto [key,c]:one[b]){
      p.clear();jump(p,key,c,j-b);
      int e=encode(key);
      for(auto[k,v]:p)d.push_back({k,v.l,v.h,e});
    }
    cerr<<"arm "<<arm<<" degree "<<j<<" count "<<d.size()<<"\n";
    sort(d.begin(),d.end());size_t cnt=0;
    for(size_t t=0;t<d.size();){
      Key key=d[t].key;
      array<T,7> x{};
      do{
        auto y=d[t++];
        T v(y.l,y.h);
        if(y.mid<0)x[-y.mid-1]=v;
        else for(int u=0;u<5;u++)x[u+2]=x[u+2]+v*pow[y.mid][u];
      }while(t<d.size()&&d[t].key==key);
      add(key,x);cnt++;
    }
    cerr<<"distinct "<<cnt<<"\n";
    for(auto&[k,g]:G){
      cout<<arm<<" "<<j<<" "<<k/100<<" "<<k%100;
      for(int i=0;i<7;i++)for(int j=0;j<=i;j++)
        cout<<" "<<dn(g[i][j].l)<<" "<<up(g[i][j].h);
      cout<<"\n";
    }
  }
}
int main(){
  static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
  assert(fegetround()==FE_TONEAREST);
  cout<<setprecision(17);
  setup();group_average=false;
  Roots F,G;
  F.add(ids.at({1,0,0}));F.add(ids.at({-1,-1,0}));F.add(ids.at({-1,-1,0}));
  G.add(ids.at({1,2,0}));
  run(0,G.code());run(1,F.code());
}
