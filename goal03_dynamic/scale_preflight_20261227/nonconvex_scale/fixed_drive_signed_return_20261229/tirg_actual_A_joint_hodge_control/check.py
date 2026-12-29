from pathlib import Path
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import Counter,defaultdict
from math import factorial,isqrt
import numpy as np
from scipy.optimize import linprog
import sys,contextlib,io,json
root=Path(__file__).resolve().parent.parent
src=root/'fn_history_R3_A_hidden_q_current/joint.py'
ratio=sys.argv[-1];sys.argv=[str(src),'--joint',ratio]
e={'__file__':str(src)}
with contextlib.redirect_stdout(io.StringIO()):exec(src.read_text().split('# Directed decimal guards')[0],e)
W=e['W'];WS=e['WS'];neg=e['neg'];add=e['add'];group=e['group'];quartic=e['quartic'];canonical=e['canonical'];PL=e['PL'];PU=e['PU'];a0=e['a0'];iv=e['iv']
# S+Rcross/2 before interval. Earlier S and Rcross were separately interval evaluated.
cen=defaultdict(F,e['cross'])
for r,v in e['Rcross'].items():cen[r]+=v/2
err=e['err2']
# Build complete orbit basis of stationary exact per-mode IBS controls.
orbits=sorted(set(tuple(sorted(map(abs,k)))for k in W));O=len(orbits);idx={k:i for i,k in enumerate(orbits)}
orbitk=lambda k:tuple(sorted(map(abs,k)))
keys=set()
for k,l,j in combinations_with_replacement(W,3):
 p=neg(add(add(k,l),j))
 if p in WS and p>=j:keys.add((k,l,j,p))
rots=e['rots']; orbit=e['orbit']
mult=Counter(orbit(r) for r in keys)
counts=Counter(orbitk(k)for k in W)
basis=[]
for k in orbits:
 r=orbit(tuple(sorted((k,neg(k)))))
 v=[F(0)]*O;v[idx[k]]=counts[k]*a0[k]
 basis.append((r,PL[k],PU[k],v))
for r,m in mult.items():
 v=[F(0)]*O;denom=1
 for n in Counter(r).values():denom*=factorial(n)
 for k in r:v[idx[orbitk(k)]]+=F(m,denom)
 l,h=quartic(canonical(r))
 basis.append((r,l,h,v))
def optimize(poly,sign=1):
 pp=group(poly);con=sign*pp.get((),F(0));terms=[(sign*pp.get(r,F(0)),l,h,v)for r,l,h,v in basis];n=len(terms)
 obj=np.zeros(O+n);obj[:O]=[counts[k]for k in orbits]
 A=np.zeros((2*n,O+n));b=np.zeros(2*n)
 for i,(c,l,h,v)in enumerate(terms):
  mid=(l+h)/2;rad=(h-l)/2
  obj[:O]-=float(mid)*np.array(v,dtype=float);obj[O+i]=float(rad)
  A[2*i,:O]=-np.array(v,dtype=float);A[2*i,O+i]=-1;b[2*i]=-float(c)
  A[2*i+1,:O]=np.array(v,dtype=float);A[2*i+1,O+i]=-1;b[2*i+1]=float(c)
 res=linprog(obj,A_ub=A,b_ub=b,bounds=[(None,None)]*O+[(0,None)]*n,method='highs')
 assert res.success
 t=[F(round(x*10**9),10**9)for x in res.x[:O]]
 hi=con+sum(counts[k]*t[idx[k]]for k in orbits)
 for c,l,h,v in terms:
  z=c-sum(x*y for x,y in zip(v,t));hi+=z*(h if z>=0 else l)
 return hi,t
def sqrtup(x,D=10**12):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
lo,hi=iv(cen)[:2]; el,eh=iv(err)[:2]
ch,tw=optimize(cen); cln,tl=optimize(cen,-1); ee,te=optimize(err)
u0=hi+F('23.603')*sqrtup(eh)/2;u1=ch+F('23.603')*sqrtup(ee)/2
print(json.dumps({'ratio':ratio,'center_iv':[float(lo),float(hi)],'P2_iv':[float(el),float(eh)],'combined_before_Gibbs_upper':float(u0),'controlled_center_iv':[float(-cln),float(ch)],'controlled_P2_upper':float(ee),'controlled_combined_upper':float(u1),'controls':{'upper_center':list(map(str,tw)),'lower_center':list(map(str,tl)),'P2':list(map(str,te))}},indent=2))
