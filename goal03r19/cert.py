"""Integer outward sums of static checks and observed B certificate."""
from fractions import Fraction as F
from pathlib import Path
import numpy as np,sys,hashlib
import conf,movie,run
base=Path(__file__).resolve().parent
def load(name,shape):
    p=base/(name+'.npy')
    print(p.name,hashlib.sha256(p.read_bytes()).hexdigest())
    X=np.load(p)
    assert X.shape==shape and np.isfinite(X).all()
    assert (X[:,-2:]>=0).all()
    return X
def up(x):
    y=np.ceil(np.ldexp(x,45))
    assert abs(y).max()<2**52
    # Partial sums keep integer accumulation in range
    return F(sum(int(X.astype(np.int64).sum()) for X in np.array_split(y,len(y)//1024)),len(y)*2**45)
def test(x,b,r):
    m=sum(up(y)+F('1e-8') for y in x.T)
    print('squared norm empirical upper, fourth ratio bound, RMS hypothesis, pass',float(m),b,r,conf.test(b,r,m,len(x)))
    assert conf.test(b,r,m,len(x))
def high():
    x=load('high',(56*4096,2))
    test(x[:,:1],3432,'.021')
    test(x[:,1:],924,'.021')
def full():
    raw=load('real',(384*4096,5))
    B=conf.bound(F(21,68),F(21,68))
    assert B<=44812
    test(raw[:,3:],44812,'.068')
    w,b,f=raw[:,:3].T
    assert w.min()>0 and w.max()<4.49
    def lower(x,t,m2,err):
        t,m2,err=map(F,(t,m2,err))
        m=-up(-x)-err
        sq=up(x*x)+2*F.from_float(float(abs(x).max()))*err+err*err+F('1e-14')
        r=m-t*(sq+m2)/2-F(8,len(x))/t
        print('raw mean, second, lower',float(m),float(sq),float(r))
        return r
    z0=F('1.27615')
    z1=-lower(-w,'.0007','20.1','1e-7')
    assert z1>z0
    mu=lower(w*f,'.19','.000255','1e-10')/z1
    b2=-lower(-w*b*b,'10','1.01e-7','1e-12')/z0
    f2=-lower(-w*f*f,'22','1.93e-8','1e-12')/z0
    assert mu>0 and b2>0 and f2>mu*mu
    R=movie.R
    def rr(z):return R(z.numerator)/z.denominator
    terms=[rr(mu),movie.iv.sqrt(rr(b2)),movie.iv.sqrt(rr(f2-mu**2))]
    print('Gibbs active lower, odd RMS upper, even sd upper',float(terms[0].a),float(terms[1].b),float(terms[2].b))
    mean,kl=movie.certify(*terms)
    assert mean>R('2.5533e-6') and kl>R('4.74e-8')
    return mean,kl
if __name__=='__main__':
    run.validate()
    high()
    if '--high' not in sys.argv:full()
