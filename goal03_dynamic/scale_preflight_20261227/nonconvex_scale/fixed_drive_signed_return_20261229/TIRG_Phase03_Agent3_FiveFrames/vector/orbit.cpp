#define main legacy
#include "source.cpp"
#undef main
// h^j times the integral on the unit j-simplex, including its volume.
T simplex(vector<T> rates){
 const int N=36;
 T h=T(1)/250;
 int j=int(rates.size())-1;
 T c[N+1]; c[0]=1;
 for(T r:rates){
    assert((r*h).h<3);
    for(int k=1;k<=N;k++)c[k]=c[k]-r*h*c[k-1];
 }
 T t=1;
 for(int k=1;k<=j;k++)t=t*h/k;
 T sum=t;
 for(int k=1;k<=N;k++){t=t/(j+k);sum=sum+t*c[k];}
 // Taylor remainder on [0,3] and volume times h^j <= 1.
 T tail=1;
 for(int k=1;k<=N+1;k++)tail=tail*3/k;
 return sum+T(-tail.h,tail.h);
}
struct Entry{
    Key k; T v;
    bool operator<(const Entry& e)const{return k<e.k;}
};
vector<Entry> rows[124];
Key rotate_word(const Roots& a,int i){
    Roots b;for(int j=0;j<a.n;j++)b.add(lut[i][a.x[j]]);
    return b.code();
}
void merge_row(int p,const Roots& x,T v){
    Key k=~Key(0);
    for(int i:good[p])k=min(k,rotate_word(x,i));
    rows[first[p]].push_back({k,v});
}
T normsq(int p,Key k){
    Roots x(k);int st=0;
    for(int i:good[p])if(rotate_word(x,i)==k)st++;
    assert(st&&48%st==0);
    T y=T(st)/48;
    int old=-1,n=0;
    while(k){
        int l=k%128;k/=128;
        n=l==old?n+1:1;old=l;
        y=y*n*s[l];
    }
    return y;
}
void emit(int p,Roots& x,T c,const Roots& y,int pos,int mask,Roots& w){
    if(pos==y.n){
        int n=w.n;
        for(int j=0;j<x.n;j++)if(!(mask>>j&1))w.add(x.x[j]);
        merge_row(p,w,c);w.n=n;return;
    }
    int l=y.x[pos];
    w.add(l);emit(p,x,c,y,pos+1,mask,w);w.n--;
    for(int j=0;j<x.n;j++)if(!(mask>>j&1)&&x.x[j]==neg[l])
        emit(p,x,c*s[l],y,pos+1,mask|(1<<j),w);
}
void pair_word(Key k,T c,Key l){
    Roots x(k),w,y(l);
    for(int i=0;i<y.n;i++){
        Roots r;
        for(int j=0;j<y.n;j++)if(i!=j)r.add(y.x[j]);
        emit(y.x[i],x,c,r,0,0,w);
    }
}
int rate(Key k){
    int a=0;while(k){a+=2*dot(v[k%128],v[k%128])+5;k/=128;}return a;
}
T kernels[1200][1200];
T kernel(int r,int t){
    assert(0<r&&r<1200&&0<t&&t<1200);
    if(!kernels[r][t].h){
        assert(r<1200&&t<1200);
        kernels[r][t]=simplex({52.5,47.5,.5*r,.5*t})/simplex({52.5,47.5});
    }
    return kernels[r][t];
}
void jump(Poly& t,Key k,T c,int b){
    Roots y(k);
    for(int i=0;i<y.n;i++){
        Roots u;for(int j=0;j<y.n;j++)if(i!=j)u.add(y.x[j]);
        for(auto w:(b?B:W)[y.x[i]])mul(t,u,w,b?c:T(0)-c);
    }
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    cout<<setprecision(15)<<unitbuf;
    setup();group_average=false;
    Roots F,G;F.add(ids.at({1,0,0}));F.add(ids.at({-1,-1,0}));F.add(ids.at({-1,-1,0}));
    G.add(ids.at({1,2,0}));Key X[2]={G.code(),F.code()};
    Poly one[2][2];
    for(int a:{0,1})for(int j:{0,1})jump(one[a][j],X[a],1,j);
    for(int j:{1,0}){
       for(int b=0;b<=j;b++){
           for(auto [k,x]:one[1][b])for(auto [l,y]:one[0][j-b]){
               T u=x*y*kernel(rate(k),rate(l));
               pair_word(k,u,l);
           }
       }
       cout<<"cross emitted "<<j<<"\n";
       for(int a:{0,1}){
          Poly w,u;
          for(int b=0;b<=j;b++)for(auto [k,x]:one[a][b]){
              u.clear();jump(u,k,x,j-b);
              int r=rate(k);
              for(auto [l,y]:u)w[l]=w[l]+y*kernel(r,rate(l));
          }
          for(auto[k,x]:w)pair_word(k,a?x:T(0)-x,X[1-a]);
          cout<<"arm "<<a<<" keys "<<w.size()<<"\n";
       }
       T total;long words=0;
       for(int p=1;p<=123;p++){
          auto& row=rows[p];
          if(row.empty())continue;
          sort(row.begin(),row.end());T square;
          for(size_t i=0;i<row.size();){
             Key k=row[i].k;T x;
             do{x=x+row[i++].v;}while(i<row.size()&&row[i].k==k);
             square=square+normsq(p,k)*x*x;words++;
          }
          cout<<"shell "<<dot(v[p],v[p])/9<<" raw "<<row.size()<<" norm "<<root(square)<<"\n";
          total=total+square;vector<Entry>().swap(row);
       }
       cout<<"degree "<<j<<" keys "<<words<<" joint vector "<<root(total)<<"\n";
    }
    return 0;
}
