"""Independent rank checks for all 14,430 order statistics.
Only one branch is needed for each entry. sqrt and branch selection are proposals.
No input sampling or implicit resampling."""
import os
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import json
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
assert __debug__
home=Path(__file__).resolve().parent
report=json.loads((home.parent/'channel'/'rates.json').read_bytes())
src=home.parents[1]/'goal03r21/static.npy'
mu=F('2.974')
eta=F('.000001')
rate=F('.102')

def hi(x):return np.nextafter(x,np.inf)
def lo(x):return np.nextafter(x,-np.inf)
def u(x):
    y=hi(float(x))
    assert F(float(y))>=x
    return y
def l(x):
    y=lo(float(x))
    assert F(float(y))<=x
    return y

def choices(X,t,far):
    if far:
        return [(F('.03'),l(-2-F('.011')*84-rate*82),u(21))]
    out=[]
    for b,r in ([(F('.021'),F(1)),(F('.03'),F(2))] if t else [(F('.005'),F(2))]):
        if t:
            shift=F('0.0486')*(1/(1-24*b)-1/F('.88'))+(F('1.529')+1/r)*t/50
            v=lo(X[18]-u(shift+eta+rate))
            off=mu*(shift+rate)-rate-1-r*t/50
        else:
            v=lo(X[16]-u(eta+rate))
            off=rate*(mu-1)
        assert v.min()>0
        for h in (F(1,4),F(1,2),F('.68'),F('.82')):
            A=lo(lo(l(mu*h)*v)+l(off))
            fee=hi(u(1/(4*(1-h)))/v)
            out.append((b,A,fee))
    return out

def certify(X,Y,j):
    t=F(8) if j<0 else F(j,16)
    def poly(cols):
        # Positive monomials summed independently of Horner's rule.
        v=Y[cols[0]]
        if t:
            for n,i in enumerate(cols[1:],1):
                v=hi(v+hi(u(t**n)*Y[i]))
        return hi(v*v)
    D=poly([7,8,9,10,11,12])
    S=poly([13,14,15])
    O=poly([6,14,15])
    cases=choices(X,t,j<0)
    for p in range(6,15,2):
        C=hi(S+hi((p-2)*O))
        best=np.full_like(X[0],np.inf)
        Z=np.empty_like(best)
        P=np.empty_like(best)
        U=np.empty_like(best)
        bl=np.empty_like(best)
        bh=np.empty_like(best)
        for b,A,E in cases:
            H=hi(C+hi(D*E))
            w=p*A
            q=np.sqrt(w*w+(4*(p*p-4)*float(b))*H)
            z=np.where(w>=0,2*(p-2)*H/(q+w),(q-w)/(2*(p+2)*float(b)))
            price=z**(p//2-1)*(H+float(b)*z*z)
            use=price<best
            for out,v in [(best,price),(Z,z),(P,A),(U,H),(bl,l(b)),(bh,u(b))]:
                np.copyto(out,v,where=use)
        # Rest of this function uses only directed basic arithmetic.
        assert np.isfinite(best).all()
        Z*=1+1e-9
        assert Z.min()>0 and U.min()>0
        lin=lo(lo((p+2)*lo(bl*Z))+lo(p*P))
        assert (lo(lin*Z)>=hi((p-2)*U)).all()
        cap=hi(u(F(2,p)/rate)*hi(U+hi(bh*hi(Z*Z))))
        for _ in range(p//2-1):
            cap=hi(cap*Z)
        assert np.isfinite(cap).all()
        yield str(p),np.sort(cap)[::-1]

def run():
    assert sha256(src.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(src,allow_pickle=False).T)
    assert X.dtype==np.float64 and X.shape==(19,163840) and X[6:16].min()>0
    assert F(float(X[18].min()))>F('.119')+F('.479')+eta
    assert F(report['rate'])==rate and F(report['shift'])==1
    Y=hi(X+u(eta))
    count=0
    for slot,j in enumerate(report['t_16']+[-1]):
        for key,z in certify(X,Y,j):
            ref=report['rank_1e15'][key][slot]
            for i,b in zip(report['k'],ref,strict=True):
                assert F(float(z[i]))<=F(b,10**15),(slot,key,i,z[i],float(F(b,10**15)))
                count+=1
    assert count==14430
    return dict(rank_checks=count,source_sha256=sha256(src.read_bytes()).hexdigest(),
                condition='old Gaussian table, error <=1e-6 per column, binary64 basic operations')
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
