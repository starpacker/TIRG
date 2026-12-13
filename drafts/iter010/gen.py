s=open('quad.cpp').read()
s=s[:s.index('struct Quad')] + '''
struct Quad{
 Poly q,k,t,b[112];bool acc[112];
 I Z[9];
 int n[4]={};
 void add(I*R,I w,I a,I b){
  I ca=ch(a),cb=ch(b),l=ln(ca)-ln(cb),d=(a*a-b*b)/2.L;
  I f[]={I(1),ca,cb,ca*l,cb*(-l),d,d*d,a*a,b*b};
  for(int i=0;i<9;i++)R[i]=R[i]+w*f[i];
 }
 void panel(D x,D w){
  Poly p=q.shift(x,w),u=k.shift(x,w),v=t.shift(x,w),r[32];
  D rad=0;int j=0;bool smooth=true;
  I env=p.range();
  if(env.h < -205){n[0]++;for(auto& a:Z)a=a+I(0x1p-130L,0x1p-130L)*w;return;}
  for(int l=0;l<112;l++){
   Poly h=b[l].shift(x,w);
   I a=h.range();
   if(a.h>0&&a.n>0)smooth=false;
   if(acc[l]){
    env=env+negpart(a);
    if(a.h<=0)p=p+h;
   }else{
    if(a.n<=0){n[1]++;return;}
    rad+=h.radius(4);
    assert(j<32);r[j++]=h;
   }
  }
  rad+=p.radius(4);
  if(!smooth||rad>10||u.radius(4)>1||v.radius(4)>1){
   if(w>0x1p-21L){panel(x-w*.5L,w*.5L);panel(x+w*.5L,w*.5L);return;}
   I d=expon(env)*(2*w);
   for(int l=0;l<j;l++)d=d*positive(I(1)-expon(negpart(r[l].range())));
   add(Z,d,u.range(),v.range());
   n[2]++;return;
  }
  I R[9];
  for(int i=0;i<24;i++){
   I z=NODE[i],d=expon(eval(p,z))*WEIGHT[i];
   for(int l=0;l<j;l++)d=d*positive(I(1)-expon(negpart(eval(r[l],z))));
   add(R,d,eval(u,z),eval(v,z));
  }
  D err=0x1p-48L*D(1ULL<<j)*expon(I(p[0].h+max(mag(u[0]),mag(v[0])))).h;
  for(int l=0;l<9;l++)Z[l]=Z[l]+(R[l]+I(err,err))*w;
  n[3]++;
 }
 void run(){
  q[0]=I(0);
  assert(q[6].h<0);
  I c=I(q[4].h)+I(mag(q[5])*mag(q[5]))*inv(I(-q[6].h)*4.L);
  assert(c.h<0);
  D worst=-1e20;
  for(Poly& s:{std::ref(k),std::ref(t)}){
   assert(mag(s[0])<3&&mag(s[1])<2.5L&&mag(s[2])<.1L&&mag(s[3])<.04L);
   for(int i=4;i<7;i++)assert(mag(s[i])==0);
   D d=mag(q[3])+mag(s[3]);
   I bound=I(q[2].h+mag(s[2])+(mag(q[1])+mag(s[1]))/10.L)+I(d*d)*inv(I(-c.h)*4.L);
   worst=max(worst,bound.h);
  }
  assert(worst<-1.25L);
  panel(0,10);
  for(auto& a:Z)a=a+I(0x1p-128L,0x1p-128L);
  for(auto a:Z)emit(a);
  I l=ln(Z[1])-ln(Z[2]);
  emit(Z[3]*inv(Z[1])-l);emit(Z[4]*inv(Z[2])+l);emit(I(worst));
  for(int l:n)emit(I(l));
 }
};
int main(){
 assert(fesetround(FE_UPWARD)==0);
 mpfr_init2(&m,96);mpfr_init2(&s,96);
 double row[6509];int index=0;
 while(fread(row,8,6509,stdin)==6509){
  int col=13;
  Quad T{};
  for(int j=0;j<112;j++){
   col++;T.acc[j]=row[col++]>0;
   Poly a{},b{};
   for(Poly* p:{&T.q,&T.b[j],&a,&b})for(auto& v:p->a){v=v+I(row[col],row[col+1]);col+=2;}
   if(j<64)T.k=T.k+a;
   if(j>=48)T.t=T.t+(T.acc[j]?b:a);
  }
  assert(col==6509);
  for(int i=0;i<2;i++){
   I value=I(row[5+4*i],row[6+4*i])/50.L;
   I& t=i?T.t[0]:T.k[0];
   assert((t-value).n>=0&&(t-value).h>=0);t=value;
  }
  T.run();
  if(++index%10==0){cerr<<index<<endl;fflush(stdout);}
 }
}
'''
open('joint.cpp','w').write('#include <functional>\n'+s)
