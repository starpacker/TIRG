"""Complete second driver derivative N2 of common tensor γ reference. No physical simulations."""
from pathlib import Path
import json
src=Path(__file__).with_name('tensor.py');env={'__file__':str(src)}
exec(src.read_text().split('N=defaultdict(F);')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
def ivadd(x,y):return (x[0]+y[0],x[1]+y[1])
def ivmul(x,y):
 p=[a*b for a in x for b in y];return min(p),max(p)
@lru_cache(None)
def bpp(x):
 E=expiv((om-x)*h);X=ivsub((F(1),F(1)),E)
 return ivscale(ivmul(ivmul(ivmul(X,X),X),ivadd(ivscale(E,4*(r0+F(25,12))),X)),2)
r0=h*om
@lru_cache(None)
def ddx(x,z,y):
 if x==z:
  ss=x+y
  return ivsub(ivscale(Bprime(x),-1/ss),ivscale(ivsub(BB(y),BB(x)),1/ss**2))
 return ivscale(ivsub(phi(z,y),phi(x,y)),1/(z-x))
@lru_cache(None)
def ddxx(x,z,w,y):
 x,z,w=sorted((x,z,w))
 if x==w:
  ss=x+y
  # half second derivative of Phi
  return ivadd(ivadd(ivscale(bpp(x),-1/(2*ss)),ivscale(Bprime(x),1/ss**2)),ivscale(ivsub(BB(y),BB(x)),1/ss**3))
 return ivscale(ivsub(ddx(z,w,y),ddx(x,z,y)),1/(w-x))
@lru_cache(None)
def ddxy(x,z,y,w):
 if y!=w:return ivscale(ivsub(ddx(x,z,w),ddx(x,z,y)),1/(w-y))
 if x!=z:return ivscale(ddxy(y,w,x,z),-1)
 ss=x+y
 return ivadd(ivscale(ivsub(Bprime(x),Bprime(y)),1/ss**2),ivscale(ivsub(BB(y),BB(x)),2/ss**3))
# avoid giant denominator accumulation: midpoint quantized, carry uniform remainder for each contribution
@lru_cache(None)
def quant(iv):
 lo,hi=iv;D0=10**22;m=midpoint(iv);m=F((m*D0).numerator//(m*D0).denominator,D0)
 return m,max(abs(m-lo),abs(hi-m))
N=defaultdict(F);rad=defaultdict(F);counter=Counter()
def accum(A,B,scale,iv,kind):
 # scalar gamma contraction and product; filter all opposite-leg pairs before doing any Wick multiplication
 m,rr=quant(iv)
 for i,p in enumerate(A):
  for j,q in enumerate(B):
   if q!=neg(p):continue
   for z,t in wigprod(A[:i]+A[i+1:],B[:j]+B[j+1:]):
    key=orb(z)[0];N[key]+=scale*t*m;rad[key]+=abs(scale*t)*rr;counter[kind]+=1
# left-left and right-right (Phi antisymmetric)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 x,y=lam(left),lam(right)
 for v,bv in Bword(left).items():
  z=lam(v)
  for w,bw in Bword(v).items():
   if not any(neg(k) in right for k in w):continue
   accum(w,right,2*sg*bv*bw,ddxx(x,z,lam(w),y),'same')
# cross
x,y=lam(Fa),lam(G)
for v,bv in Bword(Fa).items():
 z=lam(v)
 for w,bw in Bword(G).items():
  if not any(neg(k) in w for k in v):continue
  accum(v,w,2*bv*bw,ddxy(x,z,y,lam(w)),'cross')
N={w:v for w,v in N.items()if v}
def led(p):return {'sd':float(sqn(p))**.5,'mean':float(p.get((),0)),'variance_exact':str(sqn(p)),'orbits':dict(Counter(map(len,p)))}
out={'scope':'complete gamma comparator N2 coefficient in actual shifted drive g; true interacting transport not bounded','N2':led(N),'rounding':led(rad),'contractions':dict(counter),'rows':[(w,str(v))for w,v in sorted(N.items())]}
print(json.dumps(out,indent=2))
Path(__file__).with_name('TENSOR2_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
