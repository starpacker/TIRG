// Verify rounded bounds using integer rational arithmetic, no physical integration.
const F=(n,d=1n)=>[BigInt(n),BigInt(d)],a=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),m=(x,y)=>F(x[0]*y[0],x[1]*y[1]),n=x=>F(-x[0],x[1]),s=(x,y)=>a(x,n(y)),v=(x,y)=>F(x[0]*y[1],x[1]*y[0]),sq=x=>m(x,x),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],q=x=>{let [p,z=""]=x.split(".");return F(BigInt((p||"0")+z),10n**BigInt(z.length))},ck=(b,msg)=>{if(!b)throw Error(msg)};
const t=q(".234"),nt=q("4.189"),n2=q("2.514"),ta=q(".0972"),aU=q(".312"),g=q(".344"),den=s(F(6),m(F(9),ta));
let z=q("8.125"),Q=sq(z);
for(let [A,sup,zUp,QUp] of [["5.10","1.325","7.73","59.68"],["4.82","1.288","7.71","59.39"],["4.81","1.287","7.71","59.38"]]){
 A=q(A);sup=q(sup);zUp=q(zUp);QUp=q(QUp);
 ck(lt(v(a(m(m(F(2,9),t),Q),m(m(F(2,3),nt),z)),den),A),"Agrad");
 ck(lt(m(A,g),sq(sup)),"sqrt");
 ck(lt(m(sq(aU),A),m(F(324),g)),"decreasing");
 let c=m(F(18),a(s(nt,m(F(9),g)),m(aU,sup))),b=m(F(18),t);
 ck(lt(a(c,m(b,zUp)),sq(zUp)),"z root");
 ck(lt(a(c,m(b,zUp)),QUp),"Q");
 z=zUp;Q=QUp;
}
const A=q("4.81"),W=m(F(9),A),J=m(ta,W),Sym=a(m(F(9),n2),m(nt,v(z,F(6)))),B=a(Sym,J);
ck(lt(J,q("4.207789")),"J");ck(lt(B,q("32.217")),"B");
ck(lt(q("32.217"),sq(m(F(2),m(q("4.188"),q(".678"))))),"density");
const R=a(m(m(F(2,9),t),Q),m(m(F(2,3),nt),z));
const B11=a(a(m(F(4),Sym),m(F(8),J)),a(m(m(F(4,3),nt),z),R));
ck(lt(B11,q("213.4")),"B11");ck(lt(Sym,q("28.02")),"trace");
ck(lt(m(q(".000000007"),m(F(9),q("28.02"))),m(ta,sq(q(".0043")))),"EPR lower");
console.log(JSON.stringify({z:7.71,Q:59.38,Agrad:4.81,W:43.29,J:4.207788,B:32.217,local_density:.678,affine_B11:213.4,trace:28.02,verified:true}));
