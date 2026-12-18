"""Analytic likelihood correction for the historical source law."""
from itertools import product
from functools import lru_cache
from mpmath import iv
iv.dps=45
R=iv.mpf
e=iv.exp
beta=R('.1375')
q=[9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9]
assert len(q)==123
@lru_cache(None)
def normalizer():
    Q=[R('1.275')+u for u in q]
    U=sum(1/t for t in Q)
    lo=sum(1/(t+U/2) for t in Q)
    assert lo>R('3.21507')
    return e(beta*lo)
@lru_cache(None)
def mgf(s):
    return e(-sum(iv.log(1-2*R(s)/(t+2)) for t in q if t)/2)
def conversion(r):
    r=R(r)
    assert r>=11
    gap=r-R('5.75')
    m=mgf(1)/iv.sqrt(iv.pi*gap)+mgf(4)*e(-3*(r-gap))
    p=m*e(-r/2-r*r/24)/R('1.273')
    return (e(beta*r)/normalizer()).b,(p*beta/(R('.5')+r/12+beta)).b
def correction():return conversion('11.25')
def risk():
    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'clock'))
    from normal import cdf
    p=cdf(39300000)
    u=192*e(-11)+576*e(-393216*p)
    assert u<R('.00324')
    print('risk',u.b)
    return u.b
def saturation():
    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'clock'))
    from normal import cdf
    levels=(15,18,21,25,30,40,50,65,85,110,150,200,274)
    radii=(45,65,80,100,130,200,300,300,300,300,300,300)
    fee=R(0)
    for x,y,h in zip(levels,levels[1:],radii):
        p=cdf((393+h)*100000)
        best=min((w*p+t).b for j in range(44,97) for w,t in [conversion(R(j)/4)])
        fee+=R(y-x)*best/100
        print('saturation',x,y,h, best)
    fee+=R('2.74')*R('4e-9')
    print('saturation with bad fields',fee.b)
    return fee.b
if __name__=='__main__':
    risk()
    print('partition lower',normalizer().a)
    print('weight and tail',*correction())
    saturation()
