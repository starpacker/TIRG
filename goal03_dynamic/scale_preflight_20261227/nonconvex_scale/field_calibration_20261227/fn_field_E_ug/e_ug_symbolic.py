"""Closed arbitrary positive Gaussian mass formulas for E leading gu response."""
import sympy as sy
from e_finite_lag_ug import *
x=sy.symbols('m',positive=True)
# Quartic visible current at R≥3 (one hidden pairing; degree2 cancels).
D=defaultdict(lambda:sy.S(0))
for k in V:
 for v in V:
  q=sub(k,v)
  if q in VS or sq(q)>9:continue
  # c_sol*s_q=(Kq−18)/(Kq+36+3m), two ordered hidden/visible slots.
  f=-sy.Rational(1,3)*(9*sq(q)-18)/(36+9*sq(q)+3*x)
  for a,b in product(V,repeat=2):
   d=sub(sub(q,a),b)
   if d in VS:D[neg(k),tuple(sorted((v,a,b,d)))]+=f
div=defaultdict(lambda:sy.S(0))
for(k,w),c in D.items():div[tuple(sorted(w+(k,)))]+=c
C={}
for(k,w),d in D.items():
 t=tuple(sorted(w+(k,)));C[k,w]=sy.factor(d-t.count(k)*div[t]/5)
f=neg(E[0]);h=(E[0],E[0],E[1],E[2]);k=neg(f);w=tuple(sorted(map(neg,h)))
current=sy.factor(C[k,w]);assert sy.simplify(current-432*(x+48)/(5*(x+12)*(x+30)*(x+36)))==0
pairing=sy.factor(current*2/(x+18)**4)
# Closed finite lag memory coefficients, R≥3.
W=set(k for k in product(range(-3,4),repeat=3)if sq(k)<=9);K={k:9*sq(k)for k in W};lam={k:x+K[k]for k in W};s={k:1/lam[k]for k in W}
def coeff(k,q,l):
 c=[sy.Rational(K[q]+K[l]-K[k],2),sy.Rational(K[k]+K[l]-K[q],2),sy.Rational(K[k]+K[q]-K[l],2)];w=[lam[k],lam[q],lam[l]];return sy.factor(c[0]-sum(a*b for a,b in zip(c,w))/sum(w))
Ah=defaultdict(lambda:0);Vh=defaultdict(lambda:0)
for i,z in enumerate(h):
 rem=h[:i]+h[i+1:]
 for j,k in enumerate(rem):
  p=add(z,k)
  if p in W:Ah[tuple(sorted(rem[:j]+rem[j+1:]+(p,)))]+=2*coeff(z,neg(k),p)*s[k]
  for l,q in enumerate(rem[j+1:],j+1):
   p=add(add(z,k),q)
   if p in W:Vh[tuple(sorted(rem[:j]+rem[j+1:l]+rem[l+1:]))+(p,)]-=s[k]*s[q]
M=defaultdict(lambda:0);N=defaultdict(lambda:0)
for w,c in Ah.items():M[sy.expand(sum(lam[k]for k in w))]+=c*(-mult(w)/6)*mass(w,s)
for w,c in Vh.items():
 q,l=map(neg,w);N[sy.expand(sum(lam[k]for k in w))]+=c*mult(w)*coeff(f,q,l)*mass(w,s)
spec={str(w):str(sy.factor(N[w]-M[w]))for w in set(M)|set(N)if sy.factor(N[w]-M[w])}
expected={'2*m + 18':'72/((m + 12)*(m + 18)**3)','2*m + 72':'-144/((m + 18)**3*(m + 30))','3*m + 108':'72/((m + 18)**3*(m + 36))'}
assert spec==expected,(spec,expected)
out=dict(scope='Closed symbolic Gaussian ug coefficient for finite-cutoff R≥3 E, positive mass; not interacting fixed-point nonperturbative claim',projected_current=str(current),pairing=str(pairing),memory_spectrum=spec,global_positive_lag_condition='0<m≤6: c1≥|c2| and H decreases in intermediate eigenvalue; positive c3 and static D >0')
(P/'E_UG_SYMBOLIC.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
