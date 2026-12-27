"""Exact combinatorial reduction of true signed degree-four camera moments.
Stationarity, space inversion, translation, permutations and time reversal.
Numerical matrix condition/nominal reference replay only; no physical coefficient."""
from itertools import combinations_with_replacement,product,permutations
from collections import defaultdict,Counter
from pathlib import Path
import json,sys,numpy as np
here=Path(__file__).resolve().parent
p=here.parents[1]/'density_filter_movie'
if not p.exists():p=Path('/tmp/tirg-active/goal03_dynamic/density_filter_movie')
sys.path.insert(0,str(p))
import score as S
def neg(k):return tuple(-x for x in k)
def cword(W,times):
    m=min(times);A=tuple(sorted((k,t-m)for k,t in zip(W,times)))
    B=tuple(sorted((neg(k),t)for k,t in A))
    return min(A,B)
def canon(W,times):
    A=cword(W,times);ma=max(times)
    B=cword(W,[ma-t for t in times])
    if A==B:return None,0
    return (A,1)if A<B else (B,-1)
def run():
    modes=sorted(S.camera('A'));blocks=[];orbits=set();counts=[]
    for W in combinations_with_replacement(modes,4):
        if any(sum(k[j]for k in W)for j in range(3)):continue
        ids=np.empty((5,)*4,dtype=object);keys=set();z=0
        for t in product(range(5),repeat=4):
            k,s=canon(W,t);ids[t]=(k,s)
            if s:keys.add(k)
            else:z+=1
        orbits.update(keys);blocks.append((W,ids))
        counts.append(dict(W=W,nonzero=5**4-z,forced_zero=z,local_orbits=len(keys)))
    O=sorted(orbits);idx={k:i for i,k in enumerate(O)};n=len(O);Q=np.zeros((n,n));theta=defaultdict(list)
    import time
    ref=S.tensors('A')
    for W,A in blocks:
        m=__import__("math").prod(__import__("math").factorial(v)for v in Counter(W).values())
        if W in ref:
            x,y,m0=ref[W];assert m==m0;X=np.array((x+y)/S.scale**6,float)/(.02**2)
        else:X=np.zeros((5,)*4) # reference signed moment *per g² benchmark* only
        # inverse covariance quadratic form on raw symmetric moment entries.
        mats=[np.array(S.inv(S.rates[k]),float)for k in W]
        Z=np.eye(1)
        for R in mats:Z=np.kron(Z,R)
        U=np.zeros((625,n));maxzero=0.
        for j,t in enumerate(product(range(5),repeat=4)):
            k,s=A[t]
            if s:
                U[j,idx[k]]=s
                # score.tensors sums all identical-mode contractions; this is the raw moment tensor.
                theta[k].append(float(X[t])*s)
            else:maxzero=max(maxzero,abs(float(X[t])))
        Q+=(U.T@Z@U)/m # raw moment tensor norm uses 1/m (m=product multiplicity factorial)
        print(W,m,'forcedzero nominal',maxzero,flush=True)
    v=np.array([np.mean(theta[k])for k in O]);spread=max(max(abs(x-v[i])for x in theta[k])for i,k in enumerate(O))
    # Note reference comparison lambda insertion may not equal physical weak g; only a diagnostic.
    la,V=np.linalg.eigh(Q);assert la[0]>0
    norm=float(v@Q@v);expected=float(json.loads((p/'checked.json').read_text())['A']['four_JS_and_KL'][0])*2/(.02**4)
    # If normalization m conventions differ, detect instead of reporting agreement.
    print('n',n,'spread',spread,'norm',norm,'reference',expected,'condition',la[-1]/la[0],flush=True)
    out=dict(scope='exact combinatorial moment basis, float metric and frozen reference calibration only; true physical weak-g moments not supplied',n_orbits=n,blocks=counts,eigen_min=float(la[0]),eigen_max=float(la[-1]),condition=float(la[-1]/la[0]),trace=float(np.trace(Q)),nominal_moment_orbit_spread=spread,nominal_quartic_norm2=norm,reference_norm2_expected=expected,relative_replay_error=float(abs(norm-expected)/expected),orbits=[[[list(k),t]for k,t in W]for W in O])
    (here/'quartic_camera_stationarity_basis.json').write_text(json.dumps(out,indent=2)+'\n')
    np.savez_compressed(here/'quartic_camera_stationarity_metric.npz',metric=Q,nominal_moment=v)
if __name__=='__main__':run()
