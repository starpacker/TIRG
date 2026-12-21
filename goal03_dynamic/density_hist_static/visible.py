"""Retain the visible conditional mean before the covariance Jensen estimate."""
from pathlib import Path
import sys
work=Path(__file__).resolve().parent
sys.path[:0]=[str(work.parent/x) for x in ['density_hist_control','density_phase_time']]
from transfer import *
import control
from functools import cache
from itertools import product as cartesian,permutations
import numpy as np
from math import comb
def read(name):return json.loads((work.parent/(name+'.json')).read_bytes())
idx={k:i for i,k in enumerate(q)}
assert idx==control.M.idx
Q=list(q.values())
maps=[bytes.maketrans(bytes(range(123)),bytes(idx[tuple(p[j]*k[i[j]]for j in range(3))]for k in q))
      for i in permutations(range(3))for p in cartesian((-1,1),repeat=3)]
@cache
def orbit(h):return {bytes(sorted(h.translate(m)))for m in maps}
@cache
def canon(h):return min(orbit(h))
@cache
def weight(h):return F(prod(fac(n)for n in Counter(h).values()),len(orbit(h)))/prod(Q[j]for j in h)
g={bytes.fromhex(h):F(round(x*10**12),10**12) for h,_,x in read('density_adjoint4/g')}
assert g[b'']==1
err=F(read('density_hist_radius/357')['error'])
@cache
def center(h):return g.get(h,F())/prod(Q[j]for j in h)
def terms(cam,s):
    modes0=[modes[a]for a in ('adc'if cam=='A'else 'ade')]
    obs=modes0+[neg(k)for k in modes0]
    out=Counter()
    for k in obs:
        if s==0:A={(k,):F(1)}
        else:
            A={h:v for h,v in defect(k,s).items()if set(h)-set(obs)}
            A[k,]=F(17 if s==1 else 23,40)
        for h,v in A.items():
            w=bytes(idx[i]for i in h)
            out[canon(w+bytes([idx[neg(k)]]))]+=v
            if k in h:out[canon(w.replace(bytes([idx[k]]),b'',1))]+=v*h.count(k)/q[k]
    assert out[b'']==2*sum(1/q[i]for i in modes0)*(F(17 if s==1 else 23,40) if s else 1)
    return out
@cache
def basis():
    C=control.columns(3)
    h=sorted(set.union(*(set(x)for x in C.values()))-{b''})
    W=np.array([float(weight(z))**.5 for z in h])
    L=np.array([[float(c[z])for c in C.values()] for z in h])*W[:,None]
    U=np.linalg.solve(L.T@L,-L.T)
    return C,h,W,U
def solve(R,seed=None):
    C,h,W,U=basis()
    if seed is None:
        p=U@(W*np.array([float(R[z])for z in h]))
        seed=[int(round(x*10**14))for x in p]
    assert len(seed)==len(C)
    S=R.copy()
    for a,c in zip(seed,C.values()):
        if a:
            for z,v in c.items():S[z]+=F(a,10**14)*v
    m=sum(center(h)*v for h,v in S.items())
    e=err*sq(sum(weight(h)*v*v for h,v in S.items()if h))
    return dict(mean=fmt(m),error=fmt(e),lower=fmt(m-e,False),upper=fmt(m+e),trial=seed)
def fourth():
    a=[1/q[modes[t]]for t in 'adc']
    def gm(p):
        return fac(p)*2**p*sum(a[0]**i*a[1]**j*a[2]**(p-i-j)for i in range(p+1)for j in range(p-i+1))
    return gm(2)+sigma*sq(gm(4)-gm(2)**2)
def price(cam,s,den,seed):
    R=terms(cam,s)
    z=solve(R,seed)
    if not s:return z
    parent=read('density_hist_join/checked')[cam]['plus'if s==1 else'minus']
    x=F(parent['actual_fourth'])
    tail=F(4,27*64)*sq(sq(x**3*fourth()))if s==1 else F()
    numer=F(z['lower'])-tail
    assert numer>0
    cost=numer**4/den**2
    z.update(dict(cap=fmt(tail),debit=fmt(cost,False),actual_fourth=parent['actual_fourth'],matrix_rms=fmt(sq(x-cost))))
    return z
def run(cam,prior):
    trial=lambda a:prior[a]['trial'] if prior else None
    d=price(cam,0,None,trial('norm'))
    out={'norm':d}
    for a,s in [('plus',1),('minus',-1)]:
        out[a]=price(cam,s,F(d['upper']),trial(a))
    return out
if __name__=="__main__":
    fn=work/'visible.json'
    old=json.loads(fn.read_bytes())if fn.exists()else {}
    rows={cam:run(cam,old.get(cam))for cam in 'AB'}
    for cam,r in rows.items():
        print(cam,{k:{key:z for key,z in v.items()if key!='trial'}for k,v in r.items()})
    if old:assert old==rows
    elif '--save'in sys.argv:
        with fn.open('x')as f:json.dump(rows,f,indent=1);f.write('\n')
