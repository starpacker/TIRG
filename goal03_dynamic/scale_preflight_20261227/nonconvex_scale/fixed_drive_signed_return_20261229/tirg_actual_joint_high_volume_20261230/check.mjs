function check(){const S=10n**18n,C=(a,b)=>(a+b-1n)/b,d=x=>{let[a,b=""]=String(x).split(".");return BigInt(a||"0")*S+BigInt((b+"0".repeat(18)).slice(0,18))},mul=(a,b)=>C(a*b,S),div=(a,b)=>C(a*S,b),M=4096n,l=d(".25"),u=d("1"),step=(u-l)/M; // exact since .75/4096 is finite dyadic with <18 places
let a=0n,b=0n;for(let i=0n;i<M;i++){let r=l+i*step,r2=r*r/S,den=9n*r2-d(".234");a+=mul(mul(mul(d("12.566372"),r2),div(S,den)),step);b+=mul(mul(mul(d("12.566372"),r2),div(S,(den*den)/S)),step)} 
// Actual left Riemann arithmetic: r2 rounded down could narrow numerator, so explicitly add 1e-10 slack to accumulated bounds (dominated by <=4096 fixed-point endpoint errors).
a+=d(".0000000001");b+=d(".0000000001");if(a>=d("1.184")||b>=d(".743"))throw Error("integral");
// Exact rational trace integral using fractions via common denominator 10^6: r=.35,l=.25 and t=.234. Compute with fixed-point lower and harmless 1e-12 subtraction.
let pow=(x,n)=>{let y=S;while(n--)y=y*x/S;return y},r=d(".35"),A=d("12.566368")*(9n*(pow(r,5)-pow(l,5))/5n-d(".234")*(pow(r,3)-pow(l,3))/(3n*S))/S-d(".000000000001");
if(A<=d(".070"))throw Error("trace");
let g=d("4.189")+div(mul(d(".234"),d(".234")),4n*(S/18n-d(".0972")/16n));g=C(g,8n);if(g>=d(".559"))throw Error("G");
let N=d("12.566368")*(S-pow(l,3))/(3n*S);let nfrac=div(mul(mul(d(".0972"),d(".559")),d(".743")),N);if(nfrac>=d(".00980"))throw Error("frac");
let vol=(d(".070")-mul(mul(d(".0972"),d(".559")),d("1.184")))/2n;if(vol<=d(".0028"))throw Error("volume");return {I1:Number(a)/Number(S),I2:Number(b)/Number(S),traceLower:Number(A)/Number(S),unstableFractionUpper:Number(nfrac)/Number(S),volumeMargin:Number(vol)/Number(S)}}
console.log(JSON.stringify(check(),null,2));
