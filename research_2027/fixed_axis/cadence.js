(function(cube){
"use strict";
function run(i){
  if(!Number.isInteger(i)||i<0||i>=24) throw Error("index");
  const b=i<16?.35:0,seed=2027013001+i;
  const [z,w]=cube.movie(b,seed,17775);
  function score(x){
    const dense=x.subarray(0,27*8888);
    const sparse=new Float64Array(dense.length);
    for(let j=0;j<8888;j++) sparse.set(x.subarray(j*54,j*54+27),j*27);
    return [cube.analyze(dense),cube.analyze(sparse,2)];
  }
  const [d,s]=score(z),[dc,sc]=score(w);
  const row={seed,b,dense:d.raw,sparse:s.raw,coarseD:dc.raw,coarseS:sc.raw,
    D1:d.diff,D2:s.diff,I1:d.integral,I2:s.integral,gamma1:d.gamma,gamma2:s.gamma,
    fail1:d.fail,fail2:s.fail,failC1:dc.fail,failC2:sc.fail};
  if(!Object.values(row).every(Number.isFinite)) throw Error("nonfinite");
  return row;
}
const api={run};
if(typeof module!=="undefined"&&typeof require==="function"){
  module.exports=api;
  if(require.main===module)
    process.stdout.write(require("./axis.js").csv(Array.from({length:24},(_,i)=>run(i))));
}
return api;
})(typeof require==="function"?require("./cube.js"):cubeAPI)
