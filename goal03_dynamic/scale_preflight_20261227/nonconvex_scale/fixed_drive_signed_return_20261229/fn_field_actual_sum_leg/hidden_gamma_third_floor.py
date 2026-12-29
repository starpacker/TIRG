from pathlib import Path
p=Path(__file__).resolve().parent.parent/'tirg_actual_B_R3_direct_source_certificate'/'certify.py'
exec(p.read_text().split('terms=[]')[0])
import sympy as sp
s=sp.symbols('se sb sc'); t=sp.symbols('t'); vars=(*s,t)
Q=s[0]+s[1]+5*s[2]; pp=s[0]*s[1]*s[2]
xi=(s[0]-s[1]+s[2])/2; eta=1000*pp*t
wp=sp.Poly(sum(sp.Rational(c.numerator,c.denominator)*xi**i*eta**j*Q**(6-i-3*j) for (i,j),c in alpha.items()),*vars)
phase_poly=-wp+2*sp.Poly(1-t,*vars)*wp.diff(t)
qp=sp.Poly(Q,*vars)
def angular4(poly,den):
 v=(zero,zero)
 for m,c in poly.terms():
   m0=m[:3]; j=m[3]; c=F(int(c.p),int(c.q))*F(comb(2*j,j),4**j)
   for k,e in enumerate(m0): c/=l[k]**e
   v=add(v,scale(mon(m0,F(den)),c))
 return v
qnorm=[]
for k,w in enumerate([1,1,5]):
 R=sp.Poly(Q-15*w*s[k],*vars)*wp+2*sp.Poly(s[k]*Q,*vars)*wp.diff(s[k])
 p0=sp.Poly(sp.prod(s[i] for i in range(3) if i!=k)/2,*vars)
 r=p0*sp.Poly(1-t,*vars)*R**2
 a=p0*sp.Poly(t,*vars)*phase_poly**2
 n=scale(add(angular4(r,17),angular4(a,15)),F(1,2))
 qnorm.append(n);print('qnorm',k,[float(v) for v in n],flush=True)
# Wick third hidden chaos, exact full retained sharp mask
from itertools import product
modes=[m for m in product(range(-3,4),repeat=3) if sum(x*x for x in m)<=9]
vis=[(0,1,0),(1,1,0),(1,2,0)];H=set(modes)-set(vis)-{tuple(-x for x in m) for m in vis}
S={m:1/(F(9*sum(x*x for x in m))+F('2.974')) for m in H}
vs=[]
for i in vis:
 v=zero
 for p in H:
  for q in H:
   r=tuple(i[k]-p[k]-q[k] for k in range(3))
   if r in H:v+=S[p]*S[q]*S[r]/6
 vs.append(v)
var=(zero,zero)
for v,n in zip(vs,qnorm):var=add(var,scale(n,v))
print('third variance floor', [float(v) for v in var], 'std floor',float(interval_sqrt(var[0])[0]),'mode variances',[float(v) for v in vs],flush=True)
assert var[0]>F('.00362295')
assert F('.425192')**2*var[0]>F('.02559')**2
print('Exact third-chaos lower > .00362295; radius Schwarz width lower > .02559')
