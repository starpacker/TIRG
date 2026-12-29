#define PRESSURE_CHECK
#include "check.cpp"
struct Row{U key;double c;};
int main(int argc,char** argv){
 setup();
 auto d=load<Row>("weights");vector<pair<double,U>> a[2];
 for(auto e:d)if(e.c!=0){
   Packed t=pack(e.key);double w=norm2(t).h*e.c*e.c;
   int n=degree(e.key);assert(n==6||n==8);
   a[(n-6)/2].push_back({w*500/t.lam,e.key});
 }
 auto extra=load<U>("pressure_keys");
 for(int j:{0,1}){
    auto &r=a[j];sort(r.rbegin(),r.rend());
    double tot=0,norm=0;
    for(int i=(int)r.size()-1;i>=0;i--){
      if(i==0||i%1000==0&&i<=10000)cout<<6+2*j<<" skip "<<i<<" price "<<sqrt(tot)<<" "<<sqrt(norm)<<"\n";
      tot+=r[i].first;norm+=r[i].first*(pack(r[i].second).lam/500.);
    }
    if(argc==3)for(int i=0;i<atoi(argv[j+1]);i++)extra.push_back(r.at(i).second);
 }
 ofstream f("acols",ios::binary);
 f.write((char*)extra.data(),extra.size()*8);assert(f);
}
