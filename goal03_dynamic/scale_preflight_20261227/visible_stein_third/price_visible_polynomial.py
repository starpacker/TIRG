"""Strict true stationary second moment of the explicit visible polynomial only."""
from conditional_lift import *
d=json.load(open(here/'first_projection.json'));W={}
for k in V:W[k]={tuple(tuple(j)for j in H):F(x)for H,x in d['coefficients'][str(k)]}
E=Counter()
for k in V:
 assert W[fh.neg(k)]=={tuple(sorted(fh.neg(i)for i in H)):x for H,x in W[k].items()}
 for H,a in W[k].items():
  for J,b in W[fh.neg(k)].items():
   def rec(i,drop,mask,c):
    R=tuple(sorted(tuple(x for l,x in enumerate(H)if not drop>>l&1)+tuple(x for l,x in enumerate(J)if not mask>>l&1)))
    assert total(R)==O
    E[R]+=c
    for p in range(i,len(H)):
     for l,j in enumerate(J):
      if not mask>>l&1 and H[p]==fh.neg(j):rec(p+1,drop|1<<p,mask|1<<l,c/q[j])
   rec(0,0,0,a*b)
m=E.pop((),F());assert m==sum(sum(x*x*wc(H)for H,x in tab.items())for tab in W.values())
var=sum(x*x*wc(H)for H,x in E.items())
sig=tr.sigma
p=m+sig*tr.sq(var)
out=dict(scope='explicit pure visible polynomial only, evaluated under actual physical stationary density radius; no current or KL upper',gamma2=fmt(m),variance=fmt(var),true_mu2_upper=fmt(p),true_mu_norm_upper=fmt(tr.sq(p)),rank_mass={str(i):fmt(sum(x*x*wc(H)for H,x in E.items()if len(H)==i))for i in range(1,11)},terms=len(E))
print(json.dumps(out,indent=2))
(here/'price_visible_polynomial.json').write_text(json.dumps(out,indent=2)+'\n')
