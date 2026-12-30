const aLo=31176n,aDen=100000n;function verify(tn,td,gn,gd,hn,hd){
 // aLo² < a²=.0972
 if(aLo*aLo*10000n>=972n*aDen*aDen)throw Error("amplitude");
 const n=3n*gn*td*td-tn*tn*gd,d=3n*gd*td*td;
 if(n<=0n||aLo*n*hd<=hn*d*aDen)throw Error("lower");
 return {H_lower:Number(aLo*n)/Number(aDen*d),claimed:Number(hn)/Number(hd)};
}
console.log(JSON.stringify([verify(234n,1000n,353n,1000n,1043n,10000n),verify(30n,100n,3429n,10000n,975n,10000n)]));