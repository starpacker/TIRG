(function(verify){
"use strict";
function report(csv,stat) {
  const r=verify.parse(csv),s=JSON.parse(stat);
  if(r.length!==24) throw Error("count");
  r.forEach((x,i)=>{
    if(x.seed!==2027013001+i||x.b!==(i<16?.35:0)) throw Error("ids");
  });
  const mean=a=>a.reduce((x,y)=>x+y,0)/a.length;
  const rms=a=>Math.sqrt(mean(a.map(x=>x*x)));
  function group(rows){
    const b=rows[0].b,ref=2*b*b*s.J/.85;
    const out={n:rows.length,ref};
    for(const key of ["dense","sparse"]){
      const dense=key==="dense",raw=rows.map(x=>x[key]),err=raw.map(v=>(v-ref)/(ref||1));
      const part=out[key]={rmse:rms(err),bias:mean(err),mae:mean(err.map(Math.abs)),
        paired:rms(rows.map(x=>(x[key]-x[dense?"coarseD":"coarseS"])/(ref||1))),
        meanDiffusion:mean(rows.map(x=>x[dense?"D1":"D2"])),
        gammaPos:rows.filter(x=>x[dense?"gamma1":"gamma2"]>0).length,
        negatives:raw.filter(x=>x<0).length,
        fails:rows.reduce((t,x)=>t+(dense?x.fail1+x.failC1:x.fail2+x.failC2),0)};
      if(b){
        const lo=2*s.Jlo*b*b/.85,hi=2*s.Jhi*b*b/.85;
        const opt=mean(raw.map(x=>x*x))/mean(raw);
        const scores=[lo,hi,Math.min(hi,Math.max(lo,opt))].map(t=>rms(raw.map(v=>v/t-1)));
        part.staticBand=[Math.min(...scores),Math.max(...scores)];
      }
    }
    out.better=rows.filter(x=>Math.abs(x.sparse-ref)<Math.abs(x.dense-ref)).length;
    const loss=rows.map(x=>((x.sparse-ref)**2-(x.dense-ref)**2)/(ref||1)**2);
    out.mseDifference=mean(loss);
    out.seDifference=Math.sqrt(mean(loss.map(x=>(x-mean(loss))**2))/(rows.length-1));
    return out;
  }
  return {weak:group(r.slice(0,16)),zero:group(r.slice(16))};
}
if(typeof module!=="undefined" && typeof require==="function"){
  module.exports={report};
  if(require.main===module){
    const fs=require("fs"),read=name=>fs.readFileSync(name,"utf8");
    console.log(JSON.stringify(report(read("cadence.csv"),read("static.json")),null,2));
  }
}
return {report};
})(typeof require==="function"?require("./verify.js"):verifyAPI)
