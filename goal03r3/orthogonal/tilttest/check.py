"""Independent finite checks on the two variational inequalities."""
from mpmath import iv
from fractions import Fraction as Q
iv.dps=45
R=iv.mpf
def r(x):
    a=Q(x)
    return R(a.numerator)/a.denominator

def hermite():
    # mean .08, second .232 and endpoint 1. A third atom makes the minorant strict.
    v=list(map(r,['-.6','0','.8']))
    p=list(map(r,['.2','.55','.25']))
    u=sum(x*w for x,w in zip(v,p))
    M=sum(x*x*w for x,w in zip(v,p))
    b=R(1)
    x=(b*u-M)/(b-u)
    assert -b<x<-u<0
    h=(u-x)/(b-x)
    for i in range(1,251):
        t=R(i)/10
        a=sum(w*iv.exp(-t*y) for y,w in zip(v,p))
        lower=(1-h)*iv.exp(-t*x)+h*iv.exp(-t*b)
        assert a>lower
    print('three-atom Hermite lower tests',250)

def mixture():
    # Biased odd likelihood, independent additive readout noise, nonlinear clipping.
    b=r('.65')
    k=r('.95')
    amplitudes=list(map(r,['.05','.1','.3','.7']))
    weights=list(map(r,['.1','.25','.45','.2']))
    even=list(map(r,['.85','.96','1.1','.9']))
    odd=list(map(r,['-.03','.02','-.01','.06']))
    assert 1 in sum(w*e for w,e in zip(weights,even))
    m=sum(w*x*x*min(k,e) for w,x,e in zip(weights,amplitudes,even))
    fourth=sum(w*x**4 for w,x in zip(weights,amplitudes))
    sigma=iv.sqrt(k*fourth/m)
    points=[]
    raw=0
    for w,x,e,o in zip(weights,amplitudes,even,odd):
        for sign in (-1,1):
            for noise in (-1,1):
                y=x*sign+noise*r('.075')
                z=min(b,max(-b,y))
                raw+=w*y**4/4
                points.append((w*(e+o*sign)/4,z))
    mu=sum(w*z for w,z in points)
    assert mu>0
    c=k*27*raw/(256*b**3)
    for i in range(1,251):
        t=R(i)/10
        direct=sum(w*iv.exp(-t*z) for w,z in points)
        lower=1-t*(mu+c)+m*(iv.exp(-t*sigma)-1+t*sigma)/sigma**2
        assert direct>lower
    print('signed finite mixture including clipping',250)
if __name__=='__main__':
    assert __debug__
    hermite()
    mixture()
