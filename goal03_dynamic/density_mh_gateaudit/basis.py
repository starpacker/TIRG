"""Enclose the concrete binary64 axis and real/complex maps algebraically.
Integer modes and shells are compared against direct, non-FFT enumeration."""
from fractions import Fraction as F
from math import isqrt,factorial
from itertools import product
from pathlib import Path
import json,sys,hashlib
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_mh_gate'))
import space
def rational():
    # Machin's identity. Each next term below the stated enclosure.
    def atan(x):return sum(F((-1)**i,(2*i+1)*x**(2*i+1))for i in range(25))
    pi0=F("3.141592653589793238462643383279")
    assert abs(16*atan(5)-4*atan(239)-pi0)+F(20,51*5**51)<F('1e-30')
    def rootdown(x):
        C=10**30
        return F(isqrt(x.numerator*C*C//x.denominator),C)
    q=rootdown(F(2))
    def trig(j,even):
        a=2*pi0*j/13
        return q*sum((-1)**(i//2)*a**i/factorial(i)for i in range(0 if even else 1,61,2))
    assert F(3)**61/factorial(61)<F('1e-50')
    # 3e-29 covers angle, prefactor and Taylor errors.
    axes={(i,p):trig(i,p) for i in range(-6,7) for p in (0,1)}
    # direct rational bounds on the scalar hinge lines
    base=rootdown(1/(2*pi0))
    def phi(t):
        return base*sum((-t*t/2)**i/factorial(i)for i in range(66))
    def Q(t):
        return F(1,2)-base*t*sum((-t*t/2)**i/(factorial(i)*(2*i+1))for i in range(66))
    assert F(9,2)**66/factorial(66)<F('1e-40')
    slacks=[]
    for i,y in enumerate([398942280402,197796557402,83315470589,29306793764,8490702618,2004137181,382154319]):
        t=F(i,2)
        slacks.append(F(y,10**12)-phi(t)+t*Q(t))
    assert min(slacks)>F("5e-13")
    assert phi(F(1))/2+F("1e-25")<F(".120985363")
    assert base/2+F("1e-25")<F(".199471141")
    assert F(7,12)<F(".763762616")**2
    bound=sum(F('.54')**i/factorial(i)for i in range(30))+2*F('.54')**30/factorial(30)
    assert bound/F(".62632568")<F("2.74") and bound<F("1.717")
    return axes,q
def verify():
    axes,q=rational()
    p=space.make()
    v=0
    for i in range(13):
        for j in range(13):
            z=(i*min(j,13-j)+6)%13-6
            exact=F(1) if j==0 else axes[z,int(j<7)]
            v+=(abs(F(float(p['axis'][i,j]))-exact)+F('3e-29'))**2
    assert v<13*F('4.8e-15')**2
    def ix(z):return sum(i%13*k for i,k in zip(z,(169,13,1)))
    def c(z,col,fac):
        keys=[]
        for bits in product(*[([0,1] if i else [0])for i in z]):
            u=tuple(-abs(i) if j else abs(i) for i,j in zip(z,bits))
            a=(2*sum(i<0 and j for i,j in zip(z,bits))-sum(bits))%4
            if a%2!=col:continue
            coeff=fac*(1 if a<=1 else -1)/q**sum(i!=0 for i in z)
            keys.append((ix(u),coeff))
        return keys
    def same(idx,val,entries):
        row=[(int(k),F(float(t))) for k,t in zip(idx,val) if t!=0.]
        assert len(row)==len(entries)
        for (i,a),(j,b)in zip(sorted(row),sorted(entries)):
            assert i==j and abs(a/b-1)<F('7e-16')
    x=[i if i<=6 else i-13 for i in range(13)]
    K=[]
    for i,w in enumerate(product(x,repeat=3)):
        assert ix(w)==i
        for j in (0,1):same(p['j'][i,j],p['v'][i,j],c(w,j,1))
        if sum(k*k for k in w)<=9 and w>=tuple(-k for k in w):K.append(w)
    assert np.array_equal(K,space.k)
    for i,w in enumerate(K+K[1:]):
        same(p['ri'][i],p['rv'][i],c(w,i>=62,1 if i==0 else q if i<62 else -q))
        assert int(p['Q'][i])==1+9*sum(k*k for k in w)
    for i,a in enumerate(K):
        for j,b in enumerate(K):
            for key,r in [('plus',1),('minus',-1)]:
                assert ix(tuple(u+r*v for u,v in zip(a,b)))==p[key][i,j]
    for j,o in enumerate(((1,2,0),(2,1,0))):
        modes=[K.index(z) for z in [(1,0,0),(1,1,0),o]]
        cam=modes+[i+61 for i in modes]
        assert list(p['cam'][j])==cam
        assert list(p['hidden'][j])==sorted(set(range(123))-set(cam))
    here=space.data()
    import dense
    dense.shells()
    return {'basis_bytes_sha256':hashlib.sha256(here).hexdigest(),
            'axis_frobenius_over_sqrt13_upper':'4.8e-15','cart_relative_upper':'7.1e-16',
            'hinge_slack_lower':'4.99e-13'}
if __name__=='__main__':print(json.dumps(verify(),indent=1))
