#define PRESSURE_CHECK
#include "check.cpp"
T pairpoly(const Poly&f,const Poly&g){
 T y;for(auto [k,c]:f){auto it=g.find(k);if(it!=g.end())y=y+norm2(pack(k))*c*it->second;}return y;
}
int main(int argc,char**argv){
 assert(fegetround()==FE_TONEAREST&&argc==2);
 cout<<setprecision(15)<<unitbuf;
 setup();
 Poly q[5];
 vector<Term> t;
 for(auto w:W[z])if(w.m==3&&w.x[0]!=z&&w.x[1]!=z&&w.x[2]!=z){
    w.c=w.c*6;t.push_back(w);
 }
 cout<<"cubic cnt "<<t.size()<<"\n";
 auto h=load<Datum>(argv[1]);
 cout<<"external terms "<<h.size()<<"\n";assert(h.size()==16464&&t.size()==1116);
 for(int j=0;j<5;j++){
    for(auto [key,c]:h)if(key){
       if(!j)q[j][key]=c;
       if(j==1)for(int i=1;i<=123;i++)if(i!=z)mul(q[j],Roots(key),Term{2,{i,neg[i]},1},c);
       if(j==2)mul(q[j],Roots(key),Term{1,{z},1},c);
       if(j==3){
         mul(q[j],Roots(key),Term{2,{z,z},1},c);
         q[j][key]=q[j][key]+s[z]*c;
       }
       if(j==4)for(auto &a:t)mul(q[j],Roots(key),a,c);
    }
    for(int k=0;k<=j;k++)if((j==2||j==4)==(k==2||k==4)){
       T y=pairpoly(q[k],q[j]);cout<<"pair "<<k<<" "<<j<<" "<<y<<"\n";
       if(k==0&&j==0)assert(y.h<16176);
       if(k==0&&j==1)assert(y.l>11181);
       if(k==1&&j==1)assert(y.h<14758);
       if(k==2&&j==2)assert(y.l>72733);
       if(k==3&&j==3)assert(y.h<431411);
       if(k==1&&j==3)assert(y.l>45252);
       if(k==2&&j==4)assert(y.l>16522);
       if(k==4&&j==4)assert(y.h<49042);
    }
 }
}
