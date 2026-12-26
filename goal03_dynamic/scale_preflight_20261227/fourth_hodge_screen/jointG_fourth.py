"""Fourth-moment price for the contracted form action using block L2 and per-subset Young caps."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
from math import comb,factorial as fac
from itertools import product
from functools import cache
here=Path(__file__).resolve().parent
sys.path[:0]=['/tmp/tirg-active/goal03_dynamic/density_hodge_second','/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product']
from euclid_full_residual import four,mass,ur,fmt
raw=json.load(open(here.parent/'visible_stein_third/G_bins.json'))
G=[[{tuple(p):F(v)for p,v,n in row}for row in a]for a in raw]
def read(key):
 T=[ [[]for _ in range(d+1)]for d in range(6)]
 for d in (4,5):T[d]=json.load(open(here/(f'shifted_rank{d+1}.json' if key=='shift'else f'exact_rank{d+1}.json')))
 if key!='shift':
  for d in (4,5):T[d]=T[d]['T']
 B=[[{tuple(k):F(m,n*comb(d,j)*(1<<104))for k,m,n in row}for j,row in enumerate(a)]for d,a in enumerate(T)]
 return B
T=read('ordinary');S=read('shift')
from collections import defaultdict
JG=json.load(open(here/'G_joint.json'))
C={};D={}
for key,row in JG.items():
 e,f,c=map(int,key.split(','));m=defaultdict(F);n=defaultdict(F)
 for P,V,z in row:
  P,V=tuple(P),tuple(V);z=F(z)
  m[P]=max(m[P],z/mass.orbits(P));n[V]=max(n[V],z/mass.orbits(V))
 C[e,f,c]=dict(m);D[e,f,c]=dict(n)
@cache
def jointcap(d,a,b,e,c):
 A=S[d][a];U=T[d][b]; B=C[e,e-a,c];V=D[e,e-a,c]
 x=sum(u*B.get(p,0)*mass.orbits(p)for p,u in A.items())
 y=min(max(V.values(),default=F())*tot0(U),max(U.values(),default=F())*tot0(V),ur(sum(u*u*mass.orbits(p)for p,u in U.items())*sum(u*u*mass.orbits(p)for p,u in V.items())))
 return min(x,y)
def tot0(X):return sum(v*mass.orbits(p)for p,v in X.items())
def total(x):return sum(v*mass.orbits(p)for p,v in x.items())
@cache
def young(d,b,e,c):
 A=T[d][b]; B=G[e][c]
 x=total(A);y=total(B);ma=max(A.values(),default=F());mb=max(B.values(),default=F())
 la=sum(v*v*mass.orbits(p)for p,v in A.items());lb=sum(v*v*mass.orbits(p)for p,v in B.items())
 return min(ma*y,mb*x,ur(la*lb))
t=9
# coefficients in the symmetric whitened tensor convention
z=[F()for _ in range(t+1)];mx=[[F()for _ in range(k+1)] for k in range(t+1)]
for d in (4,5):
 for e in range(5):
  for a in range(min(d,e)+1):
   k=d+e-2*a;A=S[d][a];B=G[e][e-a]
   m=sum(u*B.get(p,0)*mass.orbits(p)for p,u in A.items())
   fac0=comb(d,a)*comb(e,a)*fac(a);z[k]+=fac0*ur(m)
   for l in range(k+1):
    bnd=sum(F(comb(d-a,b)*comb(e-a,l-b),comb(k,l))*min(young(d,b,e,l-b),jointcap(d,a,b,e,l-b))
             for b in range(max(0,l-e+a),min(l,d-a)+1))
    mx[k][l]+=fac0*ur(min(m,bnd))
tot=[v*v for v in z];M=[[min(v*v,tot[k])for v in row]for k,row in enumerate(mx)]
@cache
def dot(i,j,l,paired):
 a=i-l if paired else l;b=j-l if paired else l
 return min(tot[i]*M[j][b],tot[j]*M[i][a])
y=[F()for _ in range(2*t+1)]
for l,w,x,g,u,v in product(range(t+1),repeat=6):
 i,j,k,m=l+w+x,l+g+u,w+g+v,x+u+v
 if max(i,j,k,m)>t or not (tot[i] and tot[j] and tot[k] and tot[m]):continue
 p=fac(i)*fac(j)*fac(k)*fac(m)//(fac(l)*fac(w)*fac(x)*fac(g)*fac(u)*fac(v))
 val=min(dot(i,j,l,True)*dot(k,m,v,True),dot(i,k,w,False)*dot(j,m,u,False),dot(i,m,x,False)*dot(j,k,g,False))
 y[w+x+g+u]+=p*ur(val)
g2=sum(fac(k)*v for k,v in enumerate(tot));g4=sum(y)
old=F(json.load(open(here/'mixed_score_price.json'))['gamma4'])+F(1,10**24)
g4=min(g4,old)
sig=F('.4251917227372341')
mu2=g2+sig*ur(g4-g2*g2)if g2*g2*(1+sig*sig)<=g4 else ur((1+sig*sig)*g4)
prior=json.load(open(here/'partial_score_price.json'))
out=dict(scope='shifted block Frobenius norm, joint G subset cap and per-subset convolution Young upper and four-vertex fourth moment; no signed coefficient reconstruction',gamma2=fmt(g2,24),gamma4=fmt(g4,24),raw_fourth=fmt(sum(y),24),muL2=fmt(ur(mu2)),radius=fmt((ur(mu2)+F(prior['Rlow_plus_P']['muL2']))/2),rankL2=[fmt(ur(fac(k))*v,24)for k,v in enumerate(z)],old_e_upper=prior['old_e_upper'])
(here/'jointG_fourth.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
