"""Source-only exact-rational chosen midpoint second Fréchet tensor N0 polynomial.
No actual finite-u remainder assertion. Contract camera leg before D2; no full rank8."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import combinations
from functools import lru_cache
from math import factorial,isqrt
import json,time,hashlib
root=Path(__file__).resolve().parent
src=root/'first_source.py';e={'__file__':str(src)}
exec(src.read_text().split('base=defaultdict(F)')[0],e)
W=e['W'];Fa=e['Fa'];G=e['G'];lam=e['lam'];Dword=e['Dword'];Dk=e['Dk'];BB=e['BB'];BP=e['Bprime'];midpoint=e['midpoint'];wigprod=e['wigprod'];neg=e['neg'];norm=e['norm'];expiv=e['expiv'];weights=e['weights'];h=e['h'];om=e['om'];s=e['s'];rots=e['rots'];down=e['down'];up=e['up'];orb=e['orb']
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sc(a,c):return tuple(sorted((a[0]*c,a[1]*c)))
@lru_cache(None)
def B2(l):
 z=(F(2),F(2))
 for n,w in enumerate(weights):z=add(z,sc(expiv((om-l)*n*h),-w*n*n))
 return down(z[0]),up(z[1])
@lru_cache(None)
def phi(x,y):return sc(sub(BB(y),BB(x)),1/(x+y))
@lru_cache(None)
def px(x,y):
 return add(sc(BP(x),-1/(x+y)),sc(sub(BB(y),BB(x)),-1/(x+y)**2))
@lru_cache(None)
def ddx(x,z,y):
 if x==z:return px(x,y)
 return sc(sub(phi(z,y),phi(x,y)),1/(z-x))
@lru_cache(None)
def ddxx(x,z,w,y):
 x,z,w=sorted((x,z,w))
 if x==w:
  S=x+y
  return sc(add(add(sc(B2(x),-1/S),sc(BP(x),2/S**2)),sc(sub(BB(y),BB(x)),2/S**3)),F(1,2))
 return sc(sub(ddx(z,w,y),ddx(x,z,y)),1/(w-x))
@lru_cache(None)
def ddxy(x,z,y,w):
 if y!=w:return sc(sub(ddx(x,z,w),ddx(x,z,y)),1/(w-y))
 if x!=z:return sc(sub(sc(px(y,z),-1),sc(px(y,x),-1)),1/(z-x))
 S=x+y
 return add(sc(sub(BP(x),BP(y)),1/S**2),sc(sub(BB(y),BB(x)),2/S**3))
# fixed denominator rounded midpoint; explicitly track max exact scalar enclosure error.
maxerr=F(0)
@lru_cache(None)
def scalar(kind,*rates):
 global maxerr
 iv=(ddxx(*rates)if kind=='xx' else ddxy(*rates))
 u=F(round(midpoint(iv)*10**17),10**17)
 maxerr=max(maxerr,abs(iv[0]-u),abs(iv[1]-u))
 return u
# derivative of Wick word after D, direct product rule avoids generating uncontracted rank8 output.
@lru_cache(None)
def Dk_der(k,target):
 z=defaultdict(F)
 for w,v in Dk(k):
  n=w.count(target)
  if n:
   rr=list(w);rr.remove(target);z[tuple(rr)]+=n*v
 return tuple(z.items())
def Dword_der(w,target):
 z=defaultdict(F)
 if target in w:
  rr=list(w);rr.remove(target)
  for a,b in Dword(tuple(rr)).items():z[a]+=w.count(target)*b
 for i,k in enumerate(w):
  for new,v in Dk_der(k,target):
   for zz,c in wigprod(new,w[:i]+w[i+1:]):z[zz]+=v*c
 return {w:v for w,v in z.items()if v}
def derivpoly(w,k):
 if k not in w:return None
 t=list(w);t.remove(k);return tuple(t),w.count(k)
def sqr(x,D=10**14):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
# coefficient error propagated by absolute polynomial envelopes. For chosen rounded
# scalar each error < that term's width; accumulate total absolute non-scalar coefficient.
out=defaultdict(F);errmass=defaultdict(F)
DF=Dword(Fa);DG=Dword(G)
def accumulate(word,fac,c):
 out[word]+=fac*c;errmass[word]+=abs(fac)
start=time.monotonic()
# second derivative of first arm, with second other arm fixed.
for left,right,dir1,sg in [(Fa,G,DF,1),(G,Fa,DG,-1)]:
 for ix,(w,d1) in enumerate(dir1.items()):
  for j in set(right):
   # derivative of the other arm indexed j, so contract -(j) in Dword(w).
   r0,nj=derivpoly(right,j);target=neg(j)
   for z,d2 in Dword_der(w,target).items():
    coef=scalar('xx',lam(left),lam(w),lam(z)+e['a'](target),lam(right))
    fac=2*sg*d1*d2*nj
    for p,u in wigprod(z,r0):accumulate(p,fac*u,coef)
 print('endpoint',len(left),'processed',len(dir1),'poly words',len(out),'elapsed',time.monotonic()-start,flush=True)
 wigprod.cache_clear()
# mixed two D arms with Γ-index join, derivative multiplicity.
A=defaultdict(list);B=defaultdict(list)
for z,v in DF.items():
 for k in set(z):
  rr,n=derivpoly(z,k);A[k].append((rr,v*n,lam(z)))
for z,v in DG.items():
 for k in set(z):
  rr,n=derivpoly(z,k);B[k].append((rr,v*n,lam(z)))
pairs=0
for k,ls in A.items():
 for x,v,lx in ls:
  for y,u,ly in B.get(neg(k),[]):
   coef=scalar('xy',lam(Fa),lx,lam(G),ly);fac=2*v*u
   for p,f in wigprod(x,y):accumulate(p,fac*f,coef)
   pairs+=1
 wigprod.cache_clear()
print('mixed pairs',pairs,'words',len(out),'elapsed',time.monotonic()-start,flush=True)
# Average only neutral output orbits. Rather than every monomial *48, pop orbit support.
pending=set(out)|set(errmass);rankvar=defaultdict(F);rankerr=defaultdict(F);counts=Counter();rows=[]
while pending:
 w=min(pending) if len(pending)<200 else next(iter(pending))
 images={tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in w))for ix,sg in rots}
 pending-=images
 v=sum(out.get(z,F(0))for z in images);er=sum(errmass.get(z,F(0))for z in images)
 o=len(images);rep=min(images);q=norm(rep)/o
 rankvar[len(rep)]+=v*v*q;rankerr[len(rep)]+=er*er*q
 if v:
  counts[len(rep)]+=1;rows.append([rep,str(v)])
var=sum(v for n,v in rankvar.items()if n)
err=maxerr*sqr(sum(v for n,v in rankerr.items()if n))
res={'scope':'second Fréchet coefficient of charge tensor residual N0 around fixed analytic gamma only; actual epsilon=1 remainder NOT paid',
'elapsed_s':time.monotonic()-start,'orbit_counts':dict(counts),'gamma_sd_N2_selected_midpoint':float(sqr(var)),'exact_var':str(var),'rank_sd':{n:float(sqr(v))for n,v in rankvar.items()if n},'max_scalar_midpoint_error':str(maxerr),'gamma_sd_rounding_upper':float(err),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'exact_rounding_upper':str(err)}
print(json.dumps(res,indent=2),flush=True)
(root/'SECOND_TENSOR.json').write_text(json.dumps(res,indent=2)+'\n')
# compact full coefficient receipt for reproducibility 
(root/'N2_ROWS.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
