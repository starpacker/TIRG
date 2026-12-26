"""Diagnostic importance sampling of the actual R0 Gaussian top-rank Hodge gradient mass.
Samples are polynomial words, not physical fields or trajectories; no certification.
"""
import sys,os,struct,json,ctypes as ct,subprocess,tempfile,time
from pathlib import Path
from collections import Counter,defaultdict
from math import factorial as fac,prod
from itertools import combinations
import numpy as np
ROOT=Path('/tmp/tirg-active/goal03_dynamic')
SRC=Path('/tmp/tirg-restore-addons/goal03_dynamic/density_hodge_product')
sys.path[:0]=[str(ROOT/'density_hodge_second'),str(SRC)]
import euclid_full_residual as er
from euclid_full_residual import entries,vectors,group,hd,ip,encode,generate
here=Path(__file__).resolve().parent
N=123;scale=1<<52
raw=entries()
print('entries',len(raw),flush=True)
groups=[tuple(g[:N]) for g in group];first=[min(g[i]for g in groups)for i in range(N)]
maps=[[g for g in groups if g[i]==first[i]]for i in range(N)]
orb=Counter(first)
q=np.array([float(hd.q[i])for i in vectors])
Ftab=defaultdict(dict);Ktab=defaultdict(dict)
def mass(leg,c):
 d=len(leg)
 return (c/scale)**2*fac(d)/prod(fac(n)for n in Counter(leg).values())/prod(q[i]for i in leg)
for u in range(11592):
 n,H,*v=struct.unpack_from('<B5s2x57q',raw,u*464);H=tuple(H[:n])
 if n<4:continue
 p,c=v[:2];K=v[2:27]
 for i,a in enumerate(H):
  if i and a==H[i-1]:continue
  if c:
   for g in maps[122-a]:
    k=g[122-a];leg=tuple(sorted(g[x]for j,x in enumerate(H)if j!=i))
    key=(n-1,k);Ftab[key][leg]=c
  for j,b in enumerate(H):
   if a==b or (j and b==H[j-1]):continue
   kval=K[5*i+j]
   if not kval:continue
   for g in maps[b]:
    k=g[b];out=g[122-a];leg=tuple(sorted(g[x]for j0,x in enumerate(H)if j0!=i and j0!=j))
    Ktab[n-2,k][out,leg]=kval
 if u%3000==0:print('marks',u,flush=True)
# Replace by exact-in-grid positive mass; source rounding is not part of this pilot's statistical error.
for key,tab in Ftab.items():
 for h,c in tab.items():tab[h]=mass(h,c)
for key,tab in Ktab.items():
 for h,c in tab.items():tab[h]=mass(h[1],c)
print('marked',sum(map(len,Ftab.values())),sum(map(len,Ktab.values())),flush=True)
types={6:[(3,3),(4,2)],7:[(4,3)]}
Flist={};Klist={};Ftot={};Ktot={}
def mk(tab):
 names=list(tab);v=np.array(list(tab.values()));return names,np.cumsum(v),float(v.sum())
for k,v in Ftab.items():Flist[k],c,t=mk(v);Flist[k]=(Flist[k],c);Ftot[k]=t
for k,v in Ktab.items():Klist[k],c,t=mk(v);Klist[k]=(Klist[k],c);Ktot[k]=t
# Actual mass distribution over source pair, marked output, and oriented words.
draws={}
for d,pairs in types.items():
 w=[];l=[]
 for r,s in pairs:
  for k,n in orb.items():
   a=Ftot.get((r,k),0);b=Ktot.get((s,k),0)
   if a*b:w.append(a*b*n);l.append((r,s,k))
 draws[d]=(l,np.cumsum(w),sum(w))
source=(SRC/'euclid_full_residual.c').read_text().replace('#include "../density_oct/basis.c"','#include "'+str(ROOT/'density_oct/basis.c')+'"')
(here/'residual_inspect.c').write_text(source)
subprocess.run(['cc','-O3','-shared','-fPIC',str(here/'residual_inspect.c'),'-o',str(here/'residual_inspect.so')],check=True)
a=ct.CDLL(str(here/'residual_inspect.so'));P=ct.c_void_p;t=ct.c_int
a.init.argtypes=[P]*3;a.prepare.argtypes=[t,P,P];a.inspect.argtypes=[t,P,t,P]
assert a.init(ip(encode(h)for h in vectors),ip(int(500*hd.q[h])for h in vectors),b''.join(g[:123]for g in group))==0
assert a.prepare(11592,raw,ip(generate()))==0
rng=np.random.default_rng(202612270245)
def pick(names,cum):return names[np.searchsorted(cum,rng.random()*cum[-1],side='right')]
def sample(d):
 l,c,tot=draws[d];r,s,k=pick(l,c)
 A=pick(*Flist[r,k]);out,B=pick(*Klist[s,k])
 W=tuple(sorted(A+B+(122-out,)))
 rot=groups[int(rng.integers(48))]
 return tuple(sorted(rot[j]for j in W))
idx={k:i for i,k in enumerate(vectors)}
def proposal(W):
 d=len(W)-1;v=0.
 for z in set(W):
  H=list(W);H.remove(z);H=tuple(H)
  for r,s in types[d]:
   seen=set()
   for J in combinations(range(d),r):
    A=tuple(H[j]for j in J)
    if A in seen:continue
    seen.add(A);B=tuple(H[j]for j in range(d)if j not in J)
    k=idx.get(tuple(sum(vectors[j][c]for j in A)for c in range(3)))
    if k is None:continue
    g=maps[k][0];k0=first[k];AA=tuple(sorted(g[j]for j in A));BB=tuple(sorted(g[j]for j in B));out=g[122-z]
    v+=Ftab.get((r,k0),{}).get(AA,0)*Ktab.get((s,k0),{}).get((out,BB),0)
 return v/draws[d][2]
def price(W):
 d=len(W)-1;R={}
 for z in set(W):
  H=list(W);H.remove(z);c=(ct.c_int64*2)()
  assert a.inspect(122-z,bytes(H),d,c)==0
  R[z]=c[0]/(scale*fac(d))
 n=Counter(W);den=sum(n[z]*q[z]for z in n)
 p=sum(n[z]*q[z]*R[z]for z in n)/den
 factor=fac(d)**2/prod(fac(v)for v in n.values())/prod(q[i]for i in W)
 return factor*sum(n[z]*q[z]*R[z]**2 for z in n),factor*den*p*p
out={}
for d in (6,7):
 rows=[]
 for it in range(1500):
  W=sample(d);p=proposal(W);assert p>0
  r,g=price(W);rows.append((r/p,g/p))
  if (it+1)%500==0:print(d,it+1,np.mean(rows,axis=0),flush=True)
 v=np.array(rows);mean=np.mean(v,axis=0);ess=np.sum(v[:,0])**2/np.sum(v[:,0]**2)
 out[str(d)]=dict(samples=len(v),mass=float(mean[0]),gradient_mass=float(mean[1]),fraction=float(mean[1]/mean[0]),ess=float(ess),proposal_mass=float(draws[d][2]))
 (here/'screen_top.json').write_text(json.dumps(dict(scope='diagnostic top-rank coefficient importance sampling only; not a Gaussian or physical proof',by=out),indent=2)+'\n')
 print(d,out[str(d)],flush=True)
a.release()
