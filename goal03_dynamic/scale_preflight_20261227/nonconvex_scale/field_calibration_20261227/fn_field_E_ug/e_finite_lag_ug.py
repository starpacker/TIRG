"""Exact gu first coefficient for same-budget E quintic finite-lag witness.
Gaussian Duhamel spectral contractions, no physical acquisition.
"""
from e_projected_ug import *
from mpmath import iv
import math
iv.dps=60
def I(x):return iv.mpf(x.numerator)/x.denominator
def lo(x):return math.nextafter(float(x.a),-math.inf)
def up(x):return math.nextafter(float(x.b),math.inf)
def mass(w,s):return prod(s[k]**n*factorial(n)for k,n in Counter(w).items())
def mult(w):return F(factorial(len(w)),prod(factorial(n)for n in Counter(w).values()))
def H(a,b,c,t):
 rates=[a,b,c];v=set(rates)
 if len(v)==1:return I(t*t/2)*iv.exp(-I(a*t))
 if len(v)==2:
  x=next(z for z in v if rates.count(z)==2);y=next(z for z in v if z!=x);d=y-x
  return iv.exp(-I(x*t))*(I(t/d)-(1-iv.exp(-I(d*t)))/I(d*d))
 return sum(iv.exp(-I(x*t))/I(prod(y-x for y in rates if y!=x))for x in rates)
def K2(a,b,t):return I(t)*iv.exp(-I(a*t))if a==b else (iv.exp(-I(a*t))-iv.exp(-I(b*t)))/I(b-a)
def solve_lag(R,m):
 W=set(k for k in product(range(-R,R+1),repeat=3)if sq(k)<=R*R);K={k:9*sq(k)for k in W};lam={k:m+K[k]for k in W};s={k:1/lam[k]for k in W}
 def coeff(k,q,l):
  c=[F(K[q]+K[l]-K[k],2),F(K[k]+K[l]-K[q],2),F(K[k]+K[q]-K[l],2)];w=[lam[k],lam[q],lam[l]];return c[0]-sum(x*y for x,y in zip(c,w))/sum(w)
 f=neg(E[0]);h=(E[0],E[0],E[1],E[2]);assert summ((f,)+h)==(0,0,0)
 # A0 h degree3 (one contraction of quadratic drift with remaining h factors).
 Ah=defaultdict(F)
 # V h degree2 (two contractions of Wick cubic drift with remaining h factors).
 Vh=defaultdict(F)
 for i,z in enumerate(h):
  rem=h[:i]+h[i+1:]
  for j,k in enumerate(rem):
   p=add(z,k)
   if p in W:Ah[tuple(sorted(rem[:j]+rem[j+1:]+(p,)))]+=2*coeff(z,neg(k),p)*s[k]
   for l,q in enumerate(rem[j+1:],j+1):
    p=add(add(z,k),q)
    if p in W:Vh[tuple(sorted(rem[:j]+rem[j+1:l]+rem[l+1:]+(p,)))]-=s[k]*s[q]
 M=defaultdict(F);N=defaultdict(F)
 for w,c in Ah.items():
  # Vf=-1/6 Wick cube_f. Its word is the negation of Ah's.
  assert summ(w)==neg(f)
  v=-mult(w)/6;M[sum(lam[k]for k in w)]+=c*v*mass(w,s)
 for w,c in Vh.items():
  assert summ(w)==neg(f)
  q,l=map(neg,w);v=mult(w)*coeff(f,q,l);N[sum(lam[k]for k in w)]+=c*v*mass(w,s)
 base=solve(R,m);D=F(base['witness']['Gaussian_pairing_ug'])
 assert tuple(base['witness']['f_mode'])==f and sorted(map(tuple,base['witness']['h_conjugate_word']))==sorted(h)
 a=lam[f];b=sum(lam[k]for k in h);P={w:N.get(w,0)-M.get(w,0)for w in set(M)|set(N)};P={w:v for w,v in P.items()if v}
 rows=[]
 for t in map(F,('0.0001','0.004','0.02','0.1')):
  stat=I(D)*K2(a,b,t);mem=sum(I(v)*H(a,w,b,t)for w,v in P.items());z=2*(stat+mem)
  rows.append(dict(t=str(t),instantaneous_contribution_interval=[lo(2*stat),up(2*stat)],hidden_memory_contribution_interval=[lo(2*mem),up(2*mem)],direction_gu_coefficient_interval=[lo(z),up(z)],strict_sign='positive'if z.a>0 else 'negative'if z.b<0 else 'unresolved'))
 return dict(R=R,f=f,h=h,eigen_f=str(a),eigen_h=str(b),static_pairing=str(D),A0h_Vf_spectrum={str(w):str(v)for w,v in M.items()if v},Vh_A0f_spectrum={str(w):str(v)for w,v in N.items()if v},memory_difference_spectrum={str(w):str(v)for w,v in P.items()},rows=rows)
if __name__=='__main__':
 out=[solve_lag(R,m)for R in (2,3,4,5)]
 (P/'E_FINITE_LAG_UG.json').write_text(json.dumps(dict(scope='Gaussian perturbative gu exact finite-lag quintic direction coefficient, candidate E same three channels; no actual interacting/nonperturbative or RG claim',rows=out),indent=2)+'\n')
 for row in out:print(row['R'],row['rows'],flush=True)
