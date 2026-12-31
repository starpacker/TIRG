// Independent exact arithmetic reproduction of collaborator 06673cf's check_adaptive.py.
const F=(n,d=1n)=>[BigInt(n),BigInt(d)],add=([n,d],[a,b])=>[n*b+a*d,d*b],neg=([n,d])=>[-n,d],sub=(a,b)=>add(a,neg(b)),mul=([n,d],[a,b])=>[n*a,d*b],div=(a,[n,d])=>mul(a,[d,n]),sq=a=>mul(a,a),gt=(a,b)=>sub(a,b)[0]>0n,eq=(a,b)=>sub(a,b)[0]===0n,num=([n,d])=>Number(n)/Number(d);
const a2=mul(F(3),sq(F(18,100))),ds=sub(F(9),div(mul(F(6),a2),F(24,100))),u=div(mul(mul(F(4),a2),sq(F(1,10))),F(2)),slope=F(83,1000),x0=F(59,100),y=F(442,1000),eps=F(3,1000),g=F(9976,10000),lam=sub(mul(ds,sq(F(93,100))),F(234,1000));
const slack=t=>{let b=div(add(F(25,2),mul(F(7,2),t)),F(36)),x=add(x0,mul(slope,t)),d=div(add(F(104,100),t),F(6));let rhs=add(b,add(div(mul(F(2),add(b,u)),F(76,100)),div(mul(F(2),add(add(b,mul(F(2),mul(y,x))),add(sq(y),u))),g)));return sub(mul(F(4),mul(sub(d,eps),sub(lam,eps))),rhs)};
const checks=[gt(sq(x0),div(F(25,2),F(36))),gt(mul(F(2),mul(x0,slope)),div(F(7,2),F(36))),gt(sq(y),mul(F(2),a2)),eq(u,F(1944,1000000)),eq(ds,F(657,100)),eq(g,sub(F(1),mul(F(24,100),sq(F(1,10))))),gt(slack(F(0)),F(0)),gt(slack(F(11)),slack(F(0)))];
if(!checks.every(Boolean))throw Error("certificate failed");
console.log(JSON.stringify({checks,slack0:num(slack(F(0))),slack11:num(slack(F(11)))}));
