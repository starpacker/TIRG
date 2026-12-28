"""Existing actual Mbc source + exact restored g4 radius and already-paid source intervals. No new graph/path."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import permutations,product
from math import factorial,prod,isqrt,sqrt
import json,gzip,sys,hashlib
import numpy as np
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'fn_field_bc_static_preflight'))
import bc_direct_wick as w
PH=ROOT/'recovery_archives/phase_shared'
CO=ROOT/'recovery_archives/collab/TIRG_Phase03_mixing'
modes=list(w.K)
maps=[{k:tuple(k[p[i]]*sg[i]for i in range(3))for k in modes}for p in permutations(range(3))for sg in product((-1,1),repeat=3)]
wr=lambda x:tuple(sorted(x))
@lru_cache(None)
def canon(z):return min(wr(m[k]for k in z)for m in maps)
@lru_cache(None)
def orbit(z):return len({wr(m[k]for k in z)for m in maps})
@lru_cache(None)
def weight(z):return prod(w.var[k]for k in z)*prod(factorial(n)for n in Counter(z).values())/orbit(z)
def proj(P):
 out=defaultdict(F)
 for z,v in P.items():
  if v:out[canon(z)]+=v
 return {z:v for z,v in out.items()if v}
def comb(*terms):
 out=defaultdict(F)
 for a,p in terms:
  for z,v in p.items():out[z]+=a*v
 return {z:v for z,v in out.items()if v}
def cross(P,Q):
 if len(P)>len(Q):return cross(Q,P)
 return sum(v*Q.get(z,F())*weight(z)for z,v in P.items()if z)
@lru_cache(None)
def D(k):
 d=w.D(k)
 if k==w.O:
  d=dict(d);d[()]=F('.02')*sum(w.K[p]*w.var[p]for p in modes)-w.m*(1+sum(w.var.values())/2)-w.m**3/6
 return d
@lru_cache(None)
def Lword(z):
 out=defaultdict(F);out[z]-=sum(w.q[k]for k in z)
 for k,n in Counter(z).items():
  rem=list(z);rem.remove(k)
  for zz,v in w.mul_small(D(k),tuple(rem)).items():out[zz]+=n*v
 return proj(out)
# reconstruct existing root cube-orbit + 13 controls exactly, using frozen coefficients only.
b=(1,1,0);c=(1,2,0);a=(1,0,0);e=(0,1,0);d=(2,1,0);z=w.O
fb=wr((b,w.neg(b)));fc=wr((c,w.neg(c)))
Q=proj(w.P)
rootctrl=ROOT/'fn_history_original_typical/bc_actual_small_source/SELECTED_STATIONARY_CONTROLS.json'
ctrl=json.load(open(rootctrl));coeff=list(map(F,ctrl['coefficients']))
words=[fb,fc,wr((a,w.neg(a))),(z,),(z,z),wr((a,e,w.neg(b))),wr((b,e,w.neg(c))),wr(fb+fc),wr(fb+fb),wr(fc+fc),wr((z,)+fb),wr((z,)+fc),wr((a,c,w.neg(b),w.neg(b)))]
Q=comb((F(1),Q),*((k,Lword(x))for k,x in zip(coeff,words)))
assert Q.get((),F())==0
assert cross(Q,Q)==F(ctrl['variance'])
print('root Q exact reconstructed',len(Q),'norm',sqrt(float(cross(Q,Q))),flush=True)
# exact restored g4 center convention (oriented coefficient times factorial).
gp=PH/'fn_history_original_typical/TIRG_Phase03_typical/upper/raw/g.json'
G={}
for h,gn,v in json.load(open(gp),parse_float=Decimal):
 zz=canon(wr(tuple(modes[i]for i in bytes.fromhex(h))))
 assert zz not in G
 G[zz]=F(round(F(v)*10**12),10**12)if h else F(1)
gnorm=sum(v*v*orbit(zz)*prod(w.var[k]for k in zz)/prod(factorial(n)for n in Counter(zz).values())for zz,v in G.items()if zz)
assert gnorm<=F('.189791559169243914')**2
def center(P):return sum(v*G.get(zz,F())*prod(w.var[k]for k in zz)for zz,v in P.items())
eps=F(json.load(open(CO/'base/357.json'))['error'])
assert eps==F('.345526233362120686')
# Original true sources / already-paid intervals.
price=json.load(open(CO/'main/price.json'))
S=[];names=[];bounds=[]
def add(name,P,interval=None,project=True):
 P=proj(P)if project else P
 if interval is None:interval=[F(price[name]['lo']),F(price[name]['hi'])]
 S.append(P);names.append(name);bounds.append(tuple(interval))
def fs(k):return {wr((k,w.neg(k))):F(1),():w.var[k]}
add('Pa',fs(a));add('Pb',fs(b));add('Pc',fs(c))
add('SL',{wr((a,e,w.neg(b))):F(1)})
add('SH',{wr((a,b,w.neg(d))):F(1)})
add('M',{wr((a,e,w.neg(b),w.neg(b),b)):F(1),wr((a,e,w.neg(b))):2*w.var[b]})
add('G',{wr((e,w.neg(e),b,w.neg(b))):F(1),wr((e,w.neg(e))):w.var[b],wr((b,w.neg(b))):w.var[e],():w.var[e]*w.var[b]})
def drift(k):return comb((F(1),D(k)),(-w.q[k],{(k,):F(1)}))
add('ell',w.mul_small(drift(c),(w.neg(e),w.neg(b))))
add('ellb',w.mul_small(drift(w.neg(b)),(c,w.neg(e))))
# already-paid exact source rows; verify entire Gram and center before use.
sp=PH/'fn_history_original_typical/OBSERVED_PHASE_SOURCE_ROWS.json.gz'
src=json.load(gzip.open(sp,'rt'));js=[{}for _ in range(3)]
for h,lam,wt,vs in src['rows']:
 zz=wr(modes[i]for i in bytes.fromhex(h));assert canon(zz)==zz and weight(zz)==F(wt)
 for j,v in enumerate(vs):
  if F(v):js[j][zz]=F(v)
assert [[cross(x,y)for y in js]for x in js]==[list(map(F,r))for r in src['gram']]
assert [center(p)for p in js]==list(map(F,src['source_center']))
sh=json.load(open(PH/'fn_history_phase_graph/SHARED_PRICE.json'))
jinterval={r['source']:tuple(F(x)/10**6 for x in r['exact_interval'])for r in sh['rows']}
for j,name in enumerate(('Ja','Jminusb','Jc')):add(name,js[j],jinterval[name],False)
add('stationary_J_sum',comb((F(1),js[0]),(F(2),js[1]),(F(1),js[2])),(F(0),F(0)),False)
# actual already-paid g4 center/radius support, no new matrix construction.
keep=[i for i,p in enumerate(S)if cross(p,p)>0]
for i,p in enumerate(S):
 if i not in keep: assert bounds[i][0]<=center(p)<=bounds[i][1]
S=[S[i]for i in keep];names=[names[i]for i in keep];bounds=[bounds[i]for i in keep]
N=len(S);v0=cross(Q,Q);m0=center(Q)
v=[cross(Q,p)for p in S];m=[center(p)for p in S]
gram=[[cross(p,q)for q in S]for p in S]
norms=np.sqrt(np.array([float(gram[i][i])for i in range(N)]))
scale=np.sqrt(float(v0))/norms
H=np.array(gram,float)*scale[:,None]*scale[None,:]/float(v0)
V=np.array(v,float)*scale/float(v0)
delta=np.array([float((lo+hi)/2-mi)for (lo,hi),mi in zip(bounds,m)])*scale/np.sqrt(float(v0))
rad=np.array([float((hi-lo)/2)for lo,hi in bounds])*scale/np.sqrt(float(v0))
print('g4 Q center',float(m0),'radius',float(eps)*sqrt(float(v0)),flush=True)
outs=[]
for sign in (1,-1):
 def fun(z):
  a=z[:N]-z[N:];r=max(0.,1-2*sign*np.dot(a,V)+a@H@a)
  return a@delta+(z[:N]+z[N:])@rad+float(eps)*sqrt(r)
 res=minimize(fun,np.zeros(2*N),bounds=[(0,None)]*(2*N),method='SLSQP',options={'maxiter':1000,'ftol':1e-13})
 a=[F(round(float(x)*10**12),10**12)for x in (res.x[:N]-res.x[N:])*scale]
 nv=v0-2*sign*sum(ai*vi for ai,vi in zip(a,v))+sum(a[i]*a[j]*gram[i][j]for i in range(N)for j in range(N))
 assert nv>=0
 root=w.sqrt_hi(nv)
 fee=eps*root
 lohi=sum(ai*((hi if ai>=0 else lo)-mi)for ai,(lo,hi),mi in zip(a,bounds,m))
 upper=sign*m0+lohi+fee
 outs.append(dict(sign=sign,over= str(upper),upper_float=float(upper),norm=float(root),radius=float(fee),center=float(sign*m0+lohi),coeffs={name:str(ai)for name,ai in zip(names,a)},success=bool(res.success)))
 print('sign',sign,float(upper),'norm',float(root),'coeffs',[(n,float(x))for n,x in zip(names,a)if x],flush=True)
out={'scope':'original actual M_bc with already-paid root selected stationary Q plus exact recovered g4 residual and archived source interval synthesis, no new matrix/graph/path',
     'baseline_g4_interval':[float(m0-eps*w.sqrt_hi(v0)),float(m0+eps*w.sqrt_hi(v0))],
     'result_interval':[-outs[1]['upper_float'],outs[0]['upper_float']],
     'exact_interval':[str(-F(outs[1]['over'])),outs[0]['over']],
     'sources':names,'source_centers':[str(x)for x in m],
     'source_intervals':[[str(lo),str(hi)]for lo,hi in bounds],
     'cross_normalized':[float(vi)/sqrt(float(v0*gram[i][i])) for i,vi in enumerate(v)],
     'supports':outs,'g4_norm2':str(gnorm),'eps':str(eps),
     'input_shas':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [gp,rootctrl,sp,CO/'base/357.json',CO/'main/price.json',PH/'fn_history_phase_graph/SHARED_PRICE.json']}}
(Path(__file__).parent/'M_BC_EXISTING_SOURCE_PRICE.json').write_text(json.dumps(out,indent=2)+'\n')
print('FINAL',out['baseline_g4_interval'],out['result_interval'],flush=True)
