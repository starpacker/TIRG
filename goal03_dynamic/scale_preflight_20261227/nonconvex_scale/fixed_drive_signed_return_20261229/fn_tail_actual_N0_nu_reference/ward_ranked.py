from pathlib import Path
import contextlib,io,json
src=Path(__file__).with_name('ward_joint.py');env={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('C=defaultdict(F,N2)')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
from math import factorial,comb,isqrt
from itertools import permutations,product
def sqrtup(x,L=10**14):return F(isqrt(x.numerator*L*L//x.denominator)+1,L)
# exact low component, as ward_split
low=plus((N1,F(1)),({w:v for w,v in Bvc.items()if len(w)<=3},F(1)))
C=defaultdict(F,N2)
for w,v in low.items():
 for z,t in S.items():
  for zz,u in wigprod(w,z):C[orb(zz)[0]]+=v*t*u
C={w:v for w,v in C.items()if v}
# expand only Bvc rank5 into full orbit each coefficient / size, and precompute contracted submultiset norm dictionaries.
rot=list(product(permutations(range(3)),product((-1,1),repeat=3)))
def images(w):return {tuple(sorted(tuple(sg[j]*k[ix[j]]for j in range(3))for k in w))for ix,sg in rot}
def ixnorm(poly,n,r):
 out=defaultdict(F)
 for w,v in poly.items():
  if len(w)!=n or not v:continue
  seen=set();cnt=Counter(w)
  for I in combinations(range(n),r):
   k=tuple(w[i]for i in I)
   if k in seen:continue
   seen.add(k);a=tuple(w[i]for i in range(n)if i not in I);fac=v
   for p,m in Counter(k).items():fac*=comb(cnt[p],m)
   term=fac*fac*norm(a); L=10**30
   out[k]+=F((term.numerator*L+term.denominator-1)//term.denominator,L)
 return out
@lru_cache(None)
def imtuple(w):return tuple(images(w))
def ixnorm_orbit(poly,n,r):
 out=defaultdict(F)
 for w,v in poly.items():
  if len(w)!=n or not v:continue
  Nw=len(imtuple(w));v=v/Nw;seen=set();cnt=Counter(w)
  for I in combinations(range(n),r):
   k=tuple(w[i]for i in I)
   if k in seen:continue
   seen.add(k);a=tuple(w[i]for i in range(n)if i not in I);fac=v
   for p,m in Counter(k).items():fac*=comb(cnt[p],m)
   im=imtuple(k);term=fac*fac*norm(a)*F(Nw,len(im));L=10**30
   term=F((term.numerator*L+term.denominator-1)//term.denominator,L)
   for kk in im:out[kk]+=term
 return out
Bn=sqn({w:v for w,v in Bvc.items()if len(w)==5});Sn={n:sum(v*v*norm(w)for w,v in S.items()if len(w)==n)for n in (1,3)}
P=defaultdict(F);data={}
for n,x in Sn.items():
 # uncontracted sym-tensor norm² bounded by sum exact/upper nonsym contraction group norms incl r=0.
 top=x*Bn
 for r in range(1,min(n,5)+1):
  l=n+5-2*r;si=ixnorm(S,n,r);bi=ixnorm_orbit(Bvc,5,r);grp=defaultdict(F)
  for k,u in si.items():
   K=tuple(sorted(map(neg,k)));v=bi.get(K,F(0));q=tuple(sum(a[j]for a in k)for j in range(3));grp[q]+=norm(k)*sqrtup(u*v)
  # disjoint output retained groups by charge; within charge triangle over contracted multisets.
  raw=sum(v*v for v in grp.values());top+=raw
  val=sqrtup(F(comb(l,n-r))*raw)
  generic=factorial(r)*comb(n,r)*comb(5,r)*sqrtup(F(factorial(l),factorial(n)*factorial(5))*x*Bn)
  P[l]+=min(val,generic);data[str((n,r))]={'charge_bound':float(val),'generic':float(generic)}
 P[n+5]+=sqrtup(top)
rank=defaultdict(F)
for l in set(map(len,C))|set(P):
 if l:rank[l]=sqrtup(sqn({w:v for w,v in C.items()if len(w)==l}))+P[l]
print(json.dumps({'mean_K_exact':str(C.get((),0)),'mean_K':float(C.get((),0)),'sd_K_charge_rank_upper':float(sqrtup(sum(v*v for v in rank.values()))),'rank_K_upper':{k:float(v)for k,v in rank.items()},'rank5_contraction_comparison':data},indent=2))
