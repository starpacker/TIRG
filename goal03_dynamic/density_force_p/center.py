"""Use signed-output momentum blocks to bound the real flattenings of the Hodge center."""
from pathlib import Path
import sys
from importlib.util import module_from_spec,spec_from_file_location
from math import factorial
from collections import Counter
from itertools import combinations
import json,numpy as np
from fockbound import bounds
base=Path(__file__).resolve().parent
spec=spec_from_file_location('force_ref',base.parent/'hodge_force'/'check.py')
h=module_from_spec(spec);spec.loader.exec_module(h)
def gram_max(M):
    # The real-part tensor has half the positive-output amplitude per copy.
    return float(np.linalg.eigvalsh(M)[-1])
def inner(k):
    xyz=np.array(sorted(h.K))
    u=xyz@np.array([1,32,1024])
    modes=tuple(sorted(h.K));j=modes.index(k)
    inv=np.array([1./float(h.q[t])for t in modes])
    ss=16384
    hit=np.full(2*ss+1,-1,int)
    hit[ss+u]=np.arange(123)
    inputs=np.arange(123)
    label=u[j]
    s0=np.zeros(5)
    s0[1]=float(h.linear(k))**2*inv[j]
    s1=hit[ss+label-u]
    pos=inputs[s1>=0];Q=s1[pos]
    g2=np.zeros((123,123))
    for a,b in zip(pos,Q):
        g2[a,b]=float(h.kernel(k,(modes[a],modes[b])))*np.sqrt(inv[a]*inv[b])
    s0[2]=2.*np.linalg.norm(g2)**2
    R=(g2+g2[::-1,::-1])/2.
    op={(2,1):gram_max(R@R.T)}
    H=np.array([float(h.h(h.sub(k,i),k))for i in modes])
    zz=hit[ss+u[:,None]+u[None,:]]
    x,y=np.where(zz>=0)
    C=np.zeros((123,123))
    for a,b in zip(x,y):C[a,b]=float(h.g(modes[zz[a,b]],modes[a],modes[b]))
    G=np.zeros((123,123,123))
    for a in range(123):
        # All ordered b,c with a+b+c=k.
        b,c=np.where((label-u[a])==u[:,None]+u[None,:])
        G[a,b,c]=((H[a]*C[b,c]+H[b]*C[a,c]+H[c]*C[a,b])/3)*np.sqrt(inv[a]*inv[b]*inv[c])
    s0[3]=6.*np.linalg.norm(G)**2
    R=(G+G[::-1,::-1,::-1]).reshape(123,-1)/2
    op[3,1]=gram_max(R@R.T)
    del G,R
    # For order 4, accumulate sum of squared coefficients by partial momenta p.
    p=u[:,None]+u[None,:]
    raw=H[:,None]+H[None,:]
    a,b=np.indices((123,123))
    B=np.array([np.bincount((p+ss).ravel(),(inv[a]*inv[b]*raw**n).ravel(),minlength=2*ss+1)for n in (0,1,2)])
    hist=np.zeros((3,2*ss+1))
    offset=label-u[:,None]-u[None,:]+ss
    W=(B[0,offset]*raw**2+2*B[1,offset]*raw+B[2,offset])*inv[a]*inv[b]/24**2
    hist[1,ss+u]=W.sum(axis=1)
    hist[2]=np.bincount((p+ss).ravel(),W.ravel(),minlength=2*ss+1)
    s0[4]=24.*W.sum()
    for a in [1,2]:
        # Matrix between partial and complementary total momenta.
        Y=hist[a]
        p=np.flatnonzero(Y>0)-ss
        left=np.unique(np.r_[p,-p])
        right=np.unique(np.r_[label-p,p-label])
        M=np.zeros((len(left),len(right)))
        for sign in [1,-1]:
            M[np.searchsorted(left,sign*p),np.searchsorted(right,sign*(label-p))]+=np.sqrt(Y[ss+p])/2
        op[4,a]=gram_max(M@M.T)
    return s0,op
def run():
    info=json.loads((base.parent/'hodge_force'/'checked.json').read_bytes())['i_(D-U) H']['by_output_orbit']
    old=json.loads((base.parent/'density_multiplier_t'/'inputs.json').read_bytes())['moments']
    out={}
    for label,v in old.items():
        import ast
        k=ast.literal_eval(label)
        E,A=inner(k)
        expected=np.array(info[label]['energy_upper'],float)/info[label]['multiplicity']
        np.testing.assert_allclose(E,expected,rtol=1.e-10,atol=2.e-20)
        m=bounds(E,A,24)
        print(label,E,A,[(p,round(m[p],6),round(float(v[str(p)]),6))for p in [2,4,6,8,12,16,24]],flush=True)
        out[label]=dict(energy=E.tolist(),flat={str(t):a for t,a in A.items()},moments=m)
    return out
if __name__=='__main__':
    result=run()
    y=base/'center.json'
    if '--store'in sys.argv:
        with y.open('x')as g:json.dump(result,g,indent=1);g.write('\n')
    else:
        old=json.loads(y.read_bytes())
        for k,t in result.items():
            np.testing.assert_allclose(list(t['moments'].values()),list(old[k]['moments'].values()),rtol=1.e-9)
