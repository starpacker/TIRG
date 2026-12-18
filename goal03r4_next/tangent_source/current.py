"""Conditional certificate for the visible Gaussian source alone.
Run radial.py before using the improved high-order caps. The first line using the
old tenth moment is independent of that optional improvement.
"""
import importlib.util
from price import *
from q4 import price as q4price
from mpmath import iv
here=Path(__file__).resolve().parent
entries='0.999746 .029695 1.000405 .031641 .002916 1.003476 .034375 .003699 .000859 .000100105 .000045050'.split()
def certify():
    spec=importlib.util.spec_from_file_location('source_inputs',here.parent/'forcing'/'price.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    billed=mod.receipt()
    assert len(billed)==11
    assert all(t<iv.mpf(s) for t,s in zip(billed,entries))
    assert iv.sqrt(billed[-1])<iv.mpf(entries[-1])
    return list(map(F,entries))
def source(z,m,s,h4):
    # The Gaussian even price needs no covariance or lower bound on E².
    M=6*B/7
    a=up(rt(z[4][0])*h4/(2*(1-M*M/12)))
    odd=cov(m,s,z[2][1],z[4][2])
    o=up(odd/(1-M*M/6))
    return a,o
def evaluate(xs,plus=False,step=advance,verbose=True):
    e2,o2,e4,e2o2,o4,e6,e4o2,e2o4,o6,q,s=xs
    high={6:xs[5:9]}
    if plus:
        from radial import sharpen
        high=sharpen(xs[5:9])
    z=y0(e2,o2,e4,e2o2,o4,high)
    # Interleave even powers via Holder in each exponent.
    for n in [8,6,4,2]:
        if n==2:break
        for j in range(len(z[n])):
            opts=[z[n][j]]
            for k in range(len(z[n-2])):
                i=2*j-k
                if 0<=i<len(z[n+2]):opts.append(rt(z[n-2][k]*z[n+2][i]))
            z[n][j]=min(opts)
    bill=[]
    h4=q4price(False)
    if verbose:
        for n,L in z.items():print('initial',n,*map(float,L))
    for i in range(16):
        a,o=source(z,q,s,h4)
        if verbose:print('i, E²,O²,E4,E²O²,O4, even, odd',i,*map(float,z[2]+z[4]+[a,o]))
        bill.append((a,o))
        z=step(z)
    t=sum(sum(v) for v in bill)
    print('sum even, odd, total, average, RMS',*map(float,[*map(sum,zip(*bill)),t,t/16,rt(t)]))
    print('upper rational',t)
    return t
def main():
    x=certify()
    print('baseline without radial, full chord')
    first=evaluate(x,verbose=False)
    print('with analytic high moments, full chord')
    second=evaluate(x,True)
    assert second<first<F('.000288')
if __name__=='__main__':
    assert __debug__
    main()
