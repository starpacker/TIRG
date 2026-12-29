from pathlib import Path
import json
src=Path(__file__).with_name('check.py');env={'__file__':str(src)}
exec(src.read_text().split('# Exact r1_gamma')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
def ivsub(x,y):return (x[0]-y[1],x[1]-y[0])
def ivscale(x,c):return tuple(sorted((x[0]*c,x[1]*c)))
def phi(x,y):return ivscale(ivsub(BB(y),BB(x)),1/(x+y))
def dx(x,y,z):
 if z!=x:return ivscale(ivsub(phi(z,y),phi(x,y)),1/(z-x))
 return ivscale(ivsub(ivscale(Bprime(x),-(x+y)),ivsub(BB(y),BB(x))),1/(x+y)**2)
def gamma_words(A,B):
 z=defaultdict(F)
 for i,p in enumerate(A):
  for j,q in enumerate(B):
   if p==neg(q):
    for r,v in wigprod(A[:i]+A[i+1:],B[:j]+B[j+1:]):z[r]+=v
 return z
N=defaultdict(F);rad=defaultdict(F)
for left,right,sg in [(Fa,G,1),(G,Fa,-1)]:
 for w,v in Bword(left).items():
  c=ivscale(dx(lam(left),lam(right),lam(w)),-2*sg*v)
  for rr,cc in gamma_words(w,right).items():
   r=orb(rr)[0];c2=ivscale(c,cc)
   N[r]+=midpoint(c2);rad[r]+=(c2[1]-c2[0])/2
N={r:v for r,v in N.items()if v}
# Correct tensor u by Aγ^-1 N1_gamma, then M=-N1actual + A correction. Polynomial D correction exact.
du=act_orbit(gap_poly(N),Dword)
def led(p):return {'sd':float(sqn(p))**.5,'mean':float(p.get((),0)),'variance_exact':str(sqn(p)),'orbits':dict(Counter(map(len,p)))}
out={'scope':'complete analytic actual-driver first-order tensor N1 for Gaussian reference; true interacting N1−reference unpaid', 'N1_gamma':led(N),'rounding':led(rad),'D_Agamma_inverse_N1':led(du),'B_Agamma_inverse_N1':led(act_orbit(gap_poly(N),Bword)),'N1_rows':[(w,str(v))for w,v in N.items()]}
print(json.dumps(out,indent=2))
Path(__file__).with_name('TENSOR_LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
