from fractions import Fraction as F
from itertools import product
from math import sqrt
modes=[m for m in product(range(-3,4),repeat=3) if sum(x*x for x in m)<=9];P=set(modes)
K={p:9*sum(x*x for x in p) for p in P};a={p:F(K[p])+F('2.974') for p in P};S={p:1/a[p] for p in P}
m=F('.824');trace=sum(S.values());e0=F('.02')*sum(K[p]*S[p] for p in P)-m*(1+trace/2)-m**3/6;e1=F('2.974')-1-(m*m+trace)/2
# Norm squared of actual-reference drift, Wick expansion, exact ordered pairs/triples.
rank=[e0*e0,e1*e1*trace,F(0),F(0)]
for p in P:
 for q in P:
  k=tuple(p[j]+q[j] for j in range(3))
  if k in P:
   c=F(K[p]+K[q]-K[k],100)-m/2;rank[2]+=2*c*c*S[p]*S[q]
# convolution pair sums to avoid O(N^3) rational products
from collections import defaultdict
w=defaultdict(F)
for p in P:
 for q in P:w[tuple(p[j]+q[j] for j in range(3))]+=S[p]*S[q]
for z,v in w.items():
 for r in P:
  if tuple(z[j]+r[j] for j in range(3)) in P:rank[3]+=v*S[r]/6
print('ranks norm²',[float(v) for v in rank], 'total',float(sum(rank)), 'norm',sqrt(float(sum(rank))))
assert sum(rank)<F('100')
vis=[(0,1,0),(1,1,0),(1,2,0)]; vis=set(vis)|{tuple(-x for x in v) for v in vis};H=P-vis
mL=F(0); mH2=F(0);mH3=F(0)
wH=defaultdict(F)
for p in H:
 for q in H:
  z=tuple(p[j]+q[j] for j in range(3)); wH[z]+=S[p]*S[q]
  if z in H:
   c=F(K[p]+K[q]-K[z],100)-m/2; mH2+=2*c*c*S[p]*S[q]
for z,v in wH.items():
 for r in H:
  if tuple(z[j]+r[j] for j in range(3)) in vis:mL+=v*S[r]/6
 for r in vis:
  if tuple(z[j]+r[j] for j in range(3)) in H:mH3+=v*S[r]/2
print('matching delta b norm²: visible hidden-degree3',float(mL),'hidden hidden-degree2',float(mH2+mH3),'quadratic/cubic',float(mH2),float(mH3),'total',float(mL+mH2+mH3))
assert mL+mH2+mH3<F('3.5')
