import {readFileSync} from "node:fs";
const data=JSON.parse(readFileSync(new URL("INPUT.json",import.meta.url),"utf8"));
const rows=data.map(p=>{
 const chi=p.R**2*p.varianceEng, delta=p.R**2*p.dtEng, u=Math.exp(-delta);
 if(delta>Math.PI) throw Error("alias convexity condition");
 let deficit=0,weightSum=0;
 for(let j=1;j<p.acf.length;j++){const w=delta*u**j;weightSum+=w;deficit+=w*(1-p.acf[j]);}
 const threshold=1/(1+chi);
 const cUpper=1-deficit;
 const filteredFloor=chi*Math.max(0,1-Math.sqrt(Math.max(0,cUpper)*(1+1/chi)))**2;
 return {R:p.R,r_engineering:p.engineeringMass,tau:p.engineeringMass/p.R**2,delta_physical_s:delta,chi,bandpassScaledLower:chi*deficit,OU_threshold_scaled:chi*threshold,margin_scaled:chi*(deficit-threshold),conditional_VPj_lower:filteredFloor,uniformACFErrorTolerance_fixedChi:(deficit-threshold)/weightSum,minimumChi_fixedACF:1/deficit-1};
});
console.log(JSON.stringify({scope:"nominal finite-burn diagnostics; conditional on exact population covariance, no certified current sign",rows},null,2));