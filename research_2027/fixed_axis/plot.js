// Node.js. One point per independently initialized movie. Lines join paired readouts.
(function(){
"use strict";
function plot(report,ring,cubes,pairs) {
  const navy="#16324B",blue="#087C83",orange="#BC4B25",grid="#DDE4EA",muted="#526579";
  const s=['<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" width="1040" height="792" viewBox="0 0 1040 792">',
    '<title id="title">Single-axis entropy estimates by independent movie</title>',
    '<desc id="desc">Errors on the driven ring and cube. Paired weak and zero drive results compare two frame intervals at equal scalar counts.</desc>',
    '<rect width="1040" height="792" fill="#FFFFFF"/><g font-family="DejaVu Sans,Arial,sans-serif">'];
  function label(x,y,str,size=15,color=navy,weight=400,align="start"){
    s.push('<text x="'+x+'" y="'+y+'" font-size="'+size+'" fill="'+color+'" font-weight="'+weight+'" text-anchor="'+align+'">'+str+'</text>');
  }
  function line(x,y,X,Y,stroke=grid,w=1){
    s.push('<line x1="'+x+'" x2="'+X+'" y1="'+y+'" y2="'+Y+'" stroke="'+stroke+'" stroke-width="'+w+'"/>');
  }
  function dot(x,y,color,r=4){
    s.push('<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+color+'" stroke="#FFF" stroke-width=".8"/>');
  }
  label(38,43,"Dissipation from one fixed axis",28,navy,700);
  label(38,72,"Each dot is a movie. The shaded band marks estimates within 10% of the reference.",16,muted);
  label(38,118,"A    Driven systems",18,navy,700);
  label(565,118,"Relative error",15,muted,500,"middle");
  label(949,118,"RMSE",15,muted,500,"middle");
  const X=v=>565+780*v;
  s.push('<rect x="487" y="135" width="156" height="238" fill="#E4F5EF"/>');
  for(let i=-4;i<=4;i++){
    line(X(i/10),135,X(i/10),373,i===0?navy:grid,i===0?1.5:1);
    label(X(i/10),396,(i*10)+"%",13,muted,400,"middle");
  }
  const series=["A","B","C"].map(g=>["Ring "+g,ring.filter(x=>x.group===g).map(x=>x.raw/x.true_s-1),report.ring[g]]);
  for(const b of [.7,.35]){
    const sub=report.cube[b];
    series.push(["Cube  b = "+b.toFixed(2),cubes.filter(x=>x.b===b).map(x=>x.raw/sub.ref-1),sub]);
  }
  series.forEach(([name,values,sub],i)=>{
    const y=157+i*48;
    label(38,y+5,name,16,navy,600);label(203,y+5,"n="+sub.count,13,muted,400,"end");
    line(X(-.4),y+24,X(.4),y+24);
    values.forEach((v,j)=>dot(X(v),y+((j*3)%7-3)*4.3,i===4?orange:blue,4.3));
    label(949,y+5,(sub.rmse*100).toFixed(2)+"%",16,i===4?orange:navy,600,"middle");
  });
  line(38,427,1002,427,grid,2);
  label(38,462,"B    New paired movies, equal readout counts",19,navy,700);
  dot(720,456,muted,5);label(732,461,"Interval 0.125",14,muted);
  dot(870,456,blue,5);label(882,461,"Interval 0.25",14,blue);
  for(let region=0;region<2;region++){
    const rows=pairs.filter(x=>x.b===(region?0:.35)),ref=region?0:report.cube["0.35"].ref;
    const l=region?603:91,w=region?375:401;
    label(l,504,region?"Zero drive, signed estimate":"Weak drive, relative error",16,navy,600);
    const span=region?.3:.3;
    const Y=v=>624-94*v/span;
    for(let j=-2;j<=2;j++){
      const v=j*span/2;
      line(l,Y(v),l+w,Y(v),j===0?navy:grid,j===0?1.5:1);
      label(l-9,Y(v)+5,region?v.toFixed(2):Math.round(v*100)+"%",12,muted,400,"end");
    }
    rows.forEach((r,j)=>{
      const x=l+(j+.5)*w/rows.length;
      const a=(r.dense-ref)/(ref||1),b=(r.sparse-ref)/(ref||1);
      if(Math.max(Math.abs(a),Math.abs(b))>span)throw Error("range");
      line(x-5,Y(a),x+5,Y(b),"#9AABB8",1.8);
      dot(x-5,Y(a),muted,4.5);dot(x+5,Y(b),blue,4.5);
      label(x,740,String(j+1),12,muted,400,"middle");
    });
  }
  label(38,775,"Movie numbers follow seed order within each group. Wider intervals double the elapsed physical time.",14,muted);
  return s.join("\n")+"\n</g></svg>\n";
}
if(typeof module!=="undefined" && typeof require==="function"){
  const fs=require("fs"),parse=require("./verify.js").parse,read=x=>fs.readFileSync(x,"utf8");
  if(require.main===module) process.stdout.write(plot(JSON.parse(read("summary.json")),parse(read("films.csv")),parse(read("cubes.csv")),parse(read("cadence.csv"))));
}
return plot;
})()
