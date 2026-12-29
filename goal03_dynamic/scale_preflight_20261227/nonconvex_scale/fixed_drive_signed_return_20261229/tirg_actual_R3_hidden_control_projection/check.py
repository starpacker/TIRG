import math
from pathlib import Path
p=Path(__file__).resolve().parent.parent/'tirg_actual_B_R3_direct_source_certificate'/'certify.py'
exec(p.read_text().split('terms=[]')[0])
z2={(1,1,1):F(1)}
wts=[1,1,5];ns=[F(1,2),F(-1,2),F(1,2)]
qnorm_lo=[F('0.030036151170'),F('0.043010844894'),F('0.114372147236')]
qnorm_hi=[F('0.030036151172'),F('0.043010844896'),F('0.114372147238')]
# Replace above display-rounded qnorm values by exact certified conservative outward
# intervals if proof needs a narrow floor. 1e-9 cushion is more than enough for
# the projection diagnostic; underlying reference variance exact in companion.
qnorm_iv=[(a-F('0.000000001'),b+F('0.000000001')) for a,b in zip(qnorm_lo,qnorm_hi)]
mu=[]
for k,w in enumerate(wts):
 pair={tuple(int(i!=k) for i in range(3)):F(1,2)}
 terms=[]
 for (i,j),c in alpha.items():
  x=powp(X,i); eta=powp(I,j)
  terms.append((mul(pair,mul(x,eta)),F(3,2)+i+3*j,j,c))
  terms.append((mul(z2,mul(x,eta)),F(5,2)+i+3*j,j,c*(-F(3,2)*w-w*i-3*w*j)/F(2*j+2)))
  if i:terms.append((mul(z2,mul(powp(X,i-1),eta)),F(5,2)+i-1+3*j,j,c*i*ns[k]/F(2*j+2)))
 v=(zero,zero)
 for poly,den,j,c in terms:v=add(v,scale(angular(poly,den,j),c))
 # Γ(Z,f) homogeneous degree1 ==> E sqrt(T)
 v=times(v,scale(sqrtpi,F(15,16)))
 mu.append(v)
qz=[F(1,2)*math.prod(1/l[i] for i in range(3) if i!=k) for k in range(3)]
from itertools import product
modes=[a for a in product(range(-3,4),repeat=3) if sum(v*v for v in a)<=9]
vis=[(0,1,0),(1,1,0),(1,2,0)]
H=set(modes)-set(vis)-{tuple(-x for x in i) for i in vis}
S={a:1/(9*sum(v*v for v in a)+F('2.974')) for a in H}
vs=[]
for i in vis:
 v=zero
 for a in H:
  for b in H:
   r=tuple(i[k]-a[k]-b[k] for k in range(3))
   if r in H:v+=S[a]*S[b]*S[r]/6
 vs.append(v)
minabs=lambda a:0 if a[0]<=0<=a[1] else min(abs(v) for v in a)
proj=[(minabs(v)**2/n,max(abs(x) for x in v)**2/n) for v,n in zip(mu,qz)]
before=(zero,zero);after=(zero,zero)
for v,n,pp in zip(vs,qnorm_iv,proj):
 before=add(before,scale(n,v));after=add(after,scale(add(n,scale(pp,-1)),v))
print("per-mode Γ_i cross",[[float(v)for v in a]for a in mu])
print("per-mode optimal coefficients",[[float(v/qz[k]) for v in a]for k,a in enumerate(mu)])
print("per-mode q projection norm²",[[float(v)for v in a]for a in proj])
print("third chaos original", [float(v)for v in before], "degree2 projected remainder", [float(v)for v in after])
