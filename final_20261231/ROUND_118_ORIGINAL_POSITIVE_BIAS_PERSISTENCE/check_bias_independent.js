
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
class Q{
 constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g}
 add(o){o=q(o);return new Q(this.a*o.b+o.a*this.b,this.b*o.b)}
 neg(){return new Q(-this.a,this.b)} sub(o){return this.add(q(o).neg())}
 mul(o){o=q(o);return new Q(this.a*o.a,this.b*o.b)} div(o){o=q(o);return new Q(this.a*o.b,this.b*o.a)}
 pow(n){return new Q(this.a**BigInt(n),this.b**BigInt(n))}
 lt(o){o=q(o);return this.a*o.b<o.a*this.b} le(o){return !q(o).lt(this)}
 floor(){return this.a>=0n?this.a/this.b:-((-this.a+this.b-1n)/this.b)} ceil(){return -this.neg().floor()}
}
function q(x){if(x instanceof Q)return x;if(typeof x==="string"&&x.includes(".")){let [a,b]=x.split(".");let neg=a.startsWith("-");a=a.replace("-","");return new Q(BigInt((a||"0")+b)*(neg?-1n:1n),10n**BigInt(b.length))}return new Q(x)}
function check(c,s){if(!c)throw Error(s)}
const max=(a,b)=>q(a).lt(b)?q(b):q(a),min=(a,b)=>q(a).lt(b)?q(a):q(b);
const abs=x=>x<0n?-x:x,ceildiv=(a,b)=>new Q(a,b).ceil();
function sqrt(n){check(n>=0n,"sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
const P0=q("3.14159265"),P1=q("3.14159266"),A2=q(".0972"),ALO=q(".311769145"),AHI=q(".311769146"),C=A2.div(8);
const atan=(v,m)=>{let s=q(0);for(let j=0;j<=m;j++)s=s.add(new Q(BigInt((-1)**j),BigInt(2*j+1)*BigInt(v)**BigInt(2*j+1)));return s};
function ric(p,E){const [a,b,c,d]=p.map(BigInt),D=10n**14n,L=4096n,H=2n*abs(b)+30n*abs(c)+300n*d,den=10000n*L**4n;
 check(d*125n-abs(c)*25n-abs(b)*5n-abs(a)>0n&&E.lt(0),"exterior");
 check(H*L*L%8n===0n&&E.mul(10000).b===1n,"integer");
 function req(i){let P=i*(a*L**3n+i*(b*L*L+i*(c*L+i*d)));return ceildiv((E.mul(10000).a*L**4n-P+H*L*L/8n)*D*D,den)}
 let f=0n,prev=req(-5n*L);
 for(let i=1n-5n*L;i<=5n*L;i++){let nxt=req(i),g=f+ceildiv(f*f+prev,2n*D*L);for(let j=0;j<10;j++){let deficit=g*g+nxt-2n*D*L*(g-f);if(deficit<=0n)break;g+=ceildiv(deficit,2n*D*(L-64n))}
 let slope=2n*D*L*(g-f);check(slope>=f*f+prev&&slope>=g*g+nxt,"Riccati");check(abs(g)<=64n*D,"size");f=g;prev=nxt;}check(f<=0n,"jump");
}
function bounds(tref,Qref,t){
 const cells=128n,S=10n**16n,scale=10n**6n;
 let j0=0n,g0=0n,g1=0n,h=[0n,0n,0n,0n],hk=[0n,0n,0n,0n];
 for(let i=0n;i<cells;i++){let r=new Q(2n*i+1n,2n*cells),k=r.pow(2),y=k.mul(9).sub(tref),z=q("2.85"),s=y.add(z.div(6)),v=y.pow(2).add(y.mul(z).div(3)).add(Qref.div(36)).add(A2.mul(k).mul(q(".44")).mul(4).div(3));
 let th=new Q(sqrt(v.mul(scale**2n).floor()),scale),d=new Q(q(2n*scale).div(s.add(th)).floor(),scale);
 check(tref.lt(th)&&q(0).lt(d),"weights");
 let w=[3n,5n,7n,9n].map(n=>new Q((i+1n)**n-i**n,n*cells**n));
 j0+=d.mul(w[0]).mul(S).floor();g0+=d.mul(w[1]).mul(S).floor();g1+=d.mul(w[1]).mul(S).ceil();
 for(const [o,target] of [[0,h],[1,hk]]){const [a,b,c]=w.slice(o,o+3),u=th.sub(t);
 const iv=[u.pow(2).mul(a).add(u.mul(b).mul(18)).add(c.mul(81)).div(th.mul(4)),u.mul(a).add(b.mul(9)).div(th.mul(12)),a.div(th.mul(144)),A2.mul(b).div(th.mul(3))];
 for(let l=0;l<4;l++){check(q(0).le(iv[l]),"coefficient positivity");target[l]+=d.pow(2).mul(iv[l]).mul(S).ceil()}
 }
 }
 let Jlo=P0.mul(4n*j0).div(S),glo=P0.mul(4n*g0).div(S),ghi=P1.mul(4n*g1).div(S);
 let B=h.map(x=>P1.mul(4n*x).div(S).div(Jlo.pow(2))),H=hk.map(x=>P1.mul(-4n*x).div(S));H[0]=H[0].add(glo.mul(2));return [B,H,ghi]
}
function upper(tref,Qref,t,m0,p){let[B,H,g0]=bounds(tref,Qref,t),[a,b,c,d]=p.map(x=>new Q(x,10000));check(c.lt(0)&&q(0).le(a.add(t.mul(c).mul(18)))&&q(0).lt(m0),"mean");
 let v=[B[0].add(a.add(t.mul(c).mul(18)).mul(m0)),B[1].add(b),B[2].add(d),B[3].add(ALO.mul(c).mul(18))],e=H.slice(0,3).map(x=>x.div(q(1).sub(H[3])));
 let gamma=v[2].add(v[3].mul(e[2])).div(q(1).sub(C).add(e[2].mul(162)));
 check(q(0).lt(gamma)&&v[3].sub(gamma.mul(H[3]).mul(162)).lt(0),"dual");
 let c0=v[0].add(gamma.mul(P1.mul(24).add(AHI.mul(m0).mul(g0).mul(18)))).add(v[3].sub(gamma.mul(162)).mul(e[0])),
 c1=v[1].add(gamma.mul(t).mul(18)).add(v[3].sub(gamma.mul(162)).mul(e[1]));
 const price=z=>c0.add(c1.mul(z)).sub(gamma.mul(C).mul(z.pow(2)));
 const mid=q("1.7"),x=max(mid,c1.div(gamma.mul(C).mul(2))),y=min(mid,max(0,c1.add(q(".25")).div(gamma.mul(C).mul(2))));
 return max(price(x),price(y).add(y.mul(q(".25"))).sub(q(".425")))
}
const TRIALS=[
 [".234",".04","17.2",[25024,-16624,-5397,2226],"-1.222",".215"],
 [".215",".19","16.2",[25998,-17999,-6029,2567],"-1.199",".200"],
 [".200",".29","15.5",[27461,-19325,-6716,2901],"-1.209",".175"],
 [".175",".41","14.9",[29028,-20763,-7754,3410],"-1.122",".15625"],
 [".15625",".47","14.0",[27638,-20087,-7909,3531],"-.887",".14"],
 [".15625",".06","14.0",[27638,-20087,-7909,3531],"-.887","0"] ];
check(P0.lt(atan(5,11).mul(16).sub(atan(239,4).mul(4)))&&atan(5,10).mul(16).sub(atan(239,5).mul(4)).lt(P1),"pi");
check(ALO.pow(2).lt(A2)&&A2.lt(AHI.pow(2)),"a");
const out=[];
for(const [hi,m,qr,p,energy,lo] of TRIALS){
 const E=q(energy);
 ric(p,E);ric([p[0],p[1]+2500,p[2],p[3]],E.add(q(".425")));
 const u=[lo,hi].map(t=>upper(q(hi),q(qr),q(t),q(m),p));check(max(...u).lt(E),"strict contradiction");
 out.push({lo,hi,m,lower:energy,upper_u6:u.map(x=>String(x.mul(10n**6n).ceil()))});
}
globalThis.result=out;

console.log(JSON.stringify(globalThis.result,null,2));
