// Exact enumeration of signed spatial charges; no trajectory inputs.
const cams={A:[[1,0],[1,1],[1,2]],B:[[1,0],[1,1],[2,1]]};
const expected={A:[0,6,0,114,0],B:[0,6,12,90,360]};
for(const [name,c] of Object.entries(cams)){
  const q=c.flatMap(v=>[v,v.map(x=>-x)]);
  for(let n=1;n<=5;n++){
    let count=0;
    const recur=(d,x,y)=>{if(d===n){if(x===0&&y===0)count++;return}
      for(const v of q)recur(d+1,x+v[0],y+v[1]);};
    recur(0,0,0);
    if(count!==expected[name][n-1])throw Error("charge count mismatch");
    console.log(JSON.stringify({name,n,count,ordered_time_tuples:count*5**n}));
  }
}
