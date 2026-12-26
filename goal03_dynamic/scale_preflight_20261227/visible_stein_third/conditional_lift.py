"""First hidden divergence of actual D; explicit pure-visible component of M(C+P+S).
Exact rational Gaussian conditional projections, NOT yet true conditional error cost.
"""
import os,sys,json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement
from functools import cache
from collections import Counter,defaultdict
from math import prod,factorial as fac
root=Path('/tmp/tirg-active/goal03_dynamic');here=Path(__file__).resolve().parent
sys.path[:0]=[str(root/'density_phase_time'),str(root/'density_hodge_second')]
import transfer as tr
import forms as fh
hd=fh.hd;q=hd.q
O=hd.O
V=set([tr.modes[x]for x in 'adc']);V|={fh.neg(x)for x in V}
V=tuple(sorted(V));VS=set(V)
@cache
def total(h):return tuple(sum(x[j]for x in h)for j in range(3))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def multi(H):return prod(fac(n)for n in Counter(H).values())
def wc(H):return F(multi(H))/prod(q[i]for i in H)
S={tuple(tuple(x)for x in r['W']):F(r['p']) for r in json.load(open('/tmp/tirg-certificate-20261226/third_hodge_rank4.json'))['table']}
@cache
def canonical(H):
 b=bytes(fh.index[x]for x in H)
 return tuple(fh.vectors[x]for x in min(fh.images(b)))
@cache
def g(k,H):
 d=len(H);assert total(H)==k
 # C D-U symmetric ordered coefficients.
 C=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 and H==(k,) else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
 W=canonical(tuple(sorted(H+(fh.neg(k),))))
 p=fh.P(k,H);s=S[W]
 return (C+p+s)*fac(d)/multi(H)
def build(k):
 W={h:v for h,v in tr.defect(k,1).items()if v}
 M=defaultdict(Counter);vis=Counter()
 for H,x in W.items():
  h=[i for i in H if i not in VS]
  if not h:vis[H]+=x;continue
  den=sum(q[i]for i in h)
  for i,n in Counter(h).items():
   R=list(H);R.remove(i);M[i][tuple(R)]+=x*n/den
 # verify exact raising divergence
 out=Counter(vis)
 for i,m in M.items():
  for H,x in m.items():out[tuple(sorted(H+(i,)))]+=q[i]*x
 assert out==Counter(W),k
 return M,vis
vis_index=defaultdict(list)
for n in range(5):
 for W in combinations_with_replacement(V,n):vis_index[n,total(W)].append(W)
def product_project(k,M,vis):
 Z=Counter(vis)
 for i,table in M.items():
  for H,x in table.items():
   Hh=tuple(j for j in H if j not in VS);Hv=tuple(j for j in H if j in VS)
   hneg=tuple(sorted(fh.neg(j)for j in Hh));r=sub(i,total(hneg))
   hfac=wc(Hh)
   for d in range(5-len(hneg)):
    for Gv in vis_index[d,r]:
     G=tuple(sorted(hneg+Gv))
     z=g(i,G)
     if not z:continue
     # all hidden legs must contract; then all choices of visible cross contractions.
     def rec(a,drop,mask,w):
      rest=tuple(sorted(tuple(j for p,j in enumerate(Hv)if not drop>>p&1)+tuple(j for p,j in enumerate(Gv)if not mask>>p&1)))
      Z[rest]+=x*z*hfac*w
      for p in range(a,len(Hv)):
       for l,j in enumerate(Gv):
        if not mask>>l&1 and j==fh.neg(Hv[p]):rec(p+1,drop|(1<<p),mask|(1<<l),w/q[j])
     rec(0,0,0,F(1))
 return {H:x for H,x in Z.items()if x}
def potential_project(W):
 # exact Gaussian visible gradient decomposition, summed output tensor coefficients
 X={k:Counter(v)for k,v in W.items()}
 words={tuple(sorted(H+(fh.neg(k),))) for k,tab in W.items() for H in tab}
 for H in words:
  n=len(H)-1;rows={}
  for j in set(H):
   R=list(H);R.remove(j);k=fh.neg(j);R=tuple(R)
   rows[j]=F(X[k].get(R,0))*multi(R)/fac(n)
  p=sum(q[j]*rows[j]for j in H)/sum(q[j]for j in H)
  for j in rows:
   R=list(H);R.remove(j);k=fh.neg(j);R=tuple(R)
   X[k][R]-=p*fac(n)/multi(R)
  assert sum(q[j]*(rows[j]-p)for j in H)==0
 return X
def norm(W):
 B=Counter()
 for k,tab in W.items():
  for H,x in tab.items():B[len(H)]+=x*x*wc(H)
 return B
def fmt(z):return tr.fmt(z)
def main():
 allW={};masses=Counter();by={}
 for k in V:
  M,vis=build(k)
  for i,t in M.items():
   for H,x in t.items():masses[len(H)]+=x*x*wc(H)
  Z=product_project(k,M,vis);allW[k]=Z
  by[str(k)]=dict(D_words=sum(len(t)for t in M.values())+len(vis),M_entries=sum(len(t)for t in M.values()),pure_visible_initial=len(vis),pure_visible_after=len(Z),gamma_M2=fmt(sum(x*x*wc(H)for v in M.values()for H,x in v.items())))
  print(k,by[str(k)],flush=True)
 X=potential_project(allW)
 E=norm(X)
 out=dict(scope='exact Gaussian hidden projection of first actual-drift conditional Stein polynomial and gradient removal; NOT true physical current bound',by=by,M_gamma2={str(d):fmt(x)for d,x in masses.items()},M_gamma_norm=fmt(tr.sq(sum(masses.values()))),visible_solenoidal_gamma2={str(d):fmt(x)for d,x in E.items()},total_visible_solenoidal_gamma2=fmt(sum(E.values())),coefficients={str(k):[[list(H),str(x)]for H,x in t.items()if x]for k,t in X.items()})
 (here/'first_projection.json').write_text(json.dumps(out,indent=2)+'\n')
 print({k:v for k,v in out.items()if k not in ('by','coefficients')},flush=True)
if __name__=='__main__':main()
