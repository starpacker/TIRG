"""Gaussian mask classes for the noisy pairs. Deterministic linear algebra only."""
from itertools import product
from math import comb,prod
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
top=Path(__file__).resolve().parents[2]
with np.load(top/'out/steady/anchor.npz') as archive:
    var=[Q(float(x)) for x in archive['var']]
assert len(var)==3
def det(M):
    """Positive leading minors checked with integer Bareiss division."""
    a=[r[:] for r in M];v=1
    for k in range(5):
        assert a[k][k]>0
        for i in range(k+1,5):
            for j in range(k+1,5):
                w=a[i][j]*a[k][k]-a[i][k]*a[k][j]
                assert w%v==0
                a[i][j]=w//v
        v=a[k][k]
    return v
def arrays(modes):
    shifts=(12,21,48)
    self_terms=[]
    volume=np.zeros((len(modes),len(modes)))
    direct=Q(1)
    for w,v in zip(shifts,var):
        h=Q(1,1000)
        c=1/(w*(1-h*w/2))
        l=1-h*w
        r=c/v
        den=r.denominator*l.denominator**16
        power=[int(den*r*l**k) for k in range(17)]
        assert all(z==den*r*l**k for k,z in enumerate(power))
        def cov(mask):
            t=[sum(mask[:j]) for j in range(5)]
            return [[den*int(i==j)+power[abs(t[i]-t[j])] for j in range(5)] for i in range(5)]
        A=cov((4,)*4)
        da=det(A)
        two=[[2*x-den*int(i==j) for j,x in enumerate(y)] for i,y in enumerate(A)]
        direct*=Q(da*da,den**5*det(two))**2
        ratio=[];data=[]
        for mask in modes:
            M=cov(mask)
            P=[[2*a-b for a,b in zip(x,y)] for x,y in zip(A,M)]
            # 2A-M and M are positive definite for all classes.
            ratio.append(Q(da*da,det(M)*det(P)))
            data.append(np.array([[float(Q(a,den)) for a in row] for row in M]))
        self_terms.append(ratio)
        X=np.array(data)
        precision=np.linalg.inv(X)
        dx=np.linalg.slogdet(X)[1]
        for i in range(len(X)):
            H=precision[i]+precision-precision[-1]
            sign,logdet=np.linalg.slogdet(H)
            assert min(sign)==1
            volume[i]+=dx[-1]-dx[i]-dx-logdet
    k=np.exp(volume)
    exact=[prod(v) for v in zip(*self_terms)]
    assert all(q>=1 for q in exact)
    assert np.max(abs(np.array(list(map(float,exact)))/np.diag(k)-1))<1e-10
    assert np.max(abs(k-k.T))<1e-9*max(np.diag(k)) and np.max(abs(k[-1]-1))<1e-11
    print('naive K second moment in the all-move Gaussian reference, 30 real coordinates',float(direct))
    print('mask classes, ordered pairs, max exact self, argmax, squared diagonal second moment ratio',len(modes),k.size,float(max(exact)),modes[exact.index(max(exact))],float(direct/(max(exact)**2)))
    for r in (.025,.05,.1,.2):
        v=np.array([prod(comb(4,j)*(1-r)**j*r**(4-j) for j in n) for n in modes])
        assert abs(sum(v)-1)<1e-12
        print('reference reject probability, pair volume, diagonal Cauchy envelope',r,float(v@k@v),float((v@np.sqrt(np.diag(k)))**2))
    assert direct>10**26
    return exact
if __name__=='__main__':
    arrays(list(product(range(5),repeat=4)))
