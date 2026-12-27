"""Outward actual-camera covariance metric for rigorous formal Gaussian weak-g moments."""
from certify_quartic_gaussian_weak import *
from quartic_camera_stationarity_basis import canon,S
from itertools import combinations_with_replacement,product
def run():
    here=Path(__file__).resolve().parent
    db=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())
    O=[tuple((tuple(k),t)for k,t in w)for w in db['orbits']];ix={w:i for i,w in enumerate(O)}
    rr=json.loads((here/'certify_quartic_gaussian_weak.json').read_text())['rows'];assert len(rr)==427
    rv=[(I(R(x['lo']))[0],I(R(x['hi']))[1])for x in rr]
    modes=sorted(S.camera('A'));total=ZERO;single=ZERO;rows=[]
    def sign(a,s):return a if s==1 else (-a[1],-a[0])
    for W in combinations_with_replacement(modes,4):
        if any(sum(k[j]for k in W)for j in range(3)):continue
        mm=prodF_local(W);T={}
        for t in product(range(5),repeat=4):
            w,s=canon(W,t);T[t]=sign(rv[ix[w]],s)if s else ZERO
        Y=T
        for axis,k in enumerate(W):
            A=S.inv(S.rates[k]);M0=[[I(A[i,j])for j in range(5)]for i in range(5)]
            z={}
            for t in product(range(5),repeat=4):
                h=ZERO
                for j in range(5):
                    u=list(t);u[axis]=j
                    h=plus(h,scale(M0[t[axis]][j],Y[tuple(u)]))
                z[t]=h
            Y=z
        a=ZERO
        for t in T:a=plus(a,scale(T[t],Y[t]))
        a=divr(a,R(mm));a=(max(0,a[0]),max(0,a[1]));total=plus(total,a)
        if len(set(W))==2:single=plus(single,a)
        rows.append(dict(W=W,lo=str(R(a[0],D)),hi=str(R(a[1],D))))
    # Prior audited true frozen noise covariance perturb <=1e-13 in fourfold inverse;
    # use conservative 1e-10. No other physical secant approximations here.
    rel=R(1,10**10)
    lower=max(R(0),R(total[0],D)*(1-rel));upper=R(total[1],D)*(1+rel)
    out=dict(scope='strict Gaussian formal weak-g fourth-chaos norm; not actual physical response',norm2_lo=str(lower),norm2_hi=str(upper),norm2_display=[float(lower),float(upper)],single_mode_norm2_upper=float(R(single[1],D)*(1+rel)),rows=rows)
    (here/'certify_quartic_gaussian_norm.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'})
def prodF_local(w):return __import__('math').prod(factorial(n)for n in Counter(w).values())
if __name__=='__main__':run()
