"""Exact orbit-aggregated full potential mass minus small purely visible mass.
Full scalar is invariant; fixed camera hidden-centered bins are exact upper bins.
"""
from conditional_lift import *
from math import comb,ceil
sys.path.insert(0,str(root/'density_hodge_second'))
import four
from itertools import permutations,product
U=10**45
@cache
def label(p):return tuple(sorted(map(abs,p)))
@cache
def orbit(p):
 return set(tuple(a*x for a,x in zip(s,v))for s in product((-1,1),repeat=3)for v in permutations(p))
def rootup(x,n):
 t=10**28;v=x*t**n;a=0;b=t
 while b**n<v:b*=2
 while b-a>1:
  m=(a+b)//2
  if m**n>=v:b=m
  else:a=m
 return F(b,t)
def main():
 B=[[Counter()for _ in range(n+1)]for n in range(6)]
 C=[[Counter()for _ in range(n+1)]for n in range(6)]
 E=Counter();vis=Counter()
 for W,size in fh.reps():
  n=len(W);k=fh.neg(W[0]);H=W[1:];d=n-1
  C0=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
  v=(C0+fh.P(k,H)+S[W])/n*fac(n)/multi(W)
  z=v*v*wc(W);E[n]+=size*z
  m=ceil(U*size*z/fac(n))
  for l in range(n+1):
   for T in combinations(W,l):B[n][l][label(total(T))]+=m
  if all(hd.K[i] in (9,18,45) for i in W):
   for I in fh.images(bytes(fh.index[i]for i in W)):
    H=tuple(fh.vectors[i]for i in I)
    if all(i in VS for i in H):
     vis[n]+=z
     for l in range(n+1):
      for T in combinations(H,l):C[n][l][total(T)]+=z/fac(n)/comb(n,l)
 H=[[{}for _ in range(n+1)]for n in range(6)]
 for n in range(1,6):
  for l in range(n+1):
   for p,v in B[n][l].items():
    Orb=orbit(p);t=F(v,U*len(Orb)*comb(n,l))
    for k in Orb:
     h=t-C[n][l].get(k,F())
     assert h>=0
     if h:H[n][l][k]=h
   m=sum(H[n][l].values())*fac(n)
   assert E[n]-vis[n]<=m<=E[n]-vis[n]+F(1,10**35)
   assert all(H[n][l].get(tuple(-x for x in k),0)==v for k,v in H[n][l].items())
 N={k:1 for n in H for a in n for k in a}
 lay=four.fourth(H,N);v=[four.ur(z)for z in lay]
 moments={2:sum(E.values())-sum(vis.values()),4:sum(lay)}
 for p in range(6,33,2):
  v=four.transfer(H,v)
  moments[p]=sum(x*x for x in v)
 out={'scope':'analytic Gaussian moments of hidden-centered potential; true transfer via certified density ratio','mass2':fmt(moments[2]),'gamma_moments':{str(n):fmt(z)for n,z in moments.items()},'gamma_Lp':{str(n):fmt(rootup(z,n))for n,z in moments.items()},'mu_Lp':{}}
 for p in (2,4,6,8,10,12,16):
  a,b=moments[p],moments[2*p]
  u=a+tr.sigma*tr.sq(b-a*a)if a*a*(1+tr.sigma**2)<=b else tr.sq((1+tr.sigma**2)*b)
  out['mu_Lp'][str(p)]=fmt(rootup(u,p))
 print(json.dumps(out,indent=2))
 (here/'potential_moments.json').write_text(json.dumps(out,indent=2)+'\n')
 (here/'potential_bins.json').write_text(json.dumps([{str(l):[[k,str(v)]for k,v in row.items()]for l,row in enumerate(n)}for n in H],separators=(',',':')))
if __name__=='__main__':main()
