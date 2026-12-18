"""Reprice the direction support for adaptive four-step conditional tilting."""
import multi_cells as m
from pathlib import Path
import bounded as b
from fractions import Fraction as F
from mpmath import iv
iv.dps=48
R=iv.mpf
here=Path(__file__).resolve().parent
def truncated_mark():
    a=R('2.5')
    # Alternating Gaussian CDF polynomial to avoid platform erf.
    u=R(1)/iv.sqrt(2*iv.pi)
    def partial(t,n):
        s=R(0)
        c=t
        for k in range(n+1):
            s+=c/(2*k+1)
            c*=-t*t/(2*(k+1))
        return 2*u*s
    p=partial(a,51)
    assert p>R('.987')
    q=R(3)
    prob=partial(q,51)
    phi=u*iv.exp(-a*a/2)
    mark=(p-2*a*phi-4*(u-phi)**2/p)*prob
    assert mark>R('.30') and F('2.5')**2+3**2<16
    print('truncated mark mass, perpendicular mass, variance lower',p.a,prob.a,mark.a)
def check():
    assert __debug__
    m.check()
    truncated_mark()
    raw=(here/'counts.txt').read_text('utf8').splitlines()
    blocks=[row.split() for row in raw if row.startswith('block ')]
    assert len(blocks)==16 and [int(t[1]) for t in blocks]==list(range(16))
    assert len(set(t[3] for t in blocks))==16
    count=[int(i) for i in raw[-2].split()[1:]]
    assert [sum(int(t[j]) for t in blocks) for j in range(7,18)]==count
    p=[R(int(i))/10**9 for i in raw[-1].split()[1:]]
    assert len(count)==len(p)==len(m.flat)==len(m.hidden)==11
    for j,x in enumerate(p):
        y=R(count[j])/2**18
        assert 0<x<y
        assert 2**18*(y*iv.log(y/x)+(1-y)*iv.log((1-y)/(1-x)))>32
    assert b.q*R('1.005')<1
    poor=R('4e-9')
    flag=b.cert.pi_tail(6)
    assert flag<R('.0001072')
    lo=sum(x*k for x,k in zip(p,m.flat))/10**9
    inc=[j-i for i,j in zip(m.flat,m.hidden)]
    assert min(inc)==0
    extra=sum(x*k for x,k in zip(p,inc))/10**9
    plain=16*(lo-poor*max(m.flat)/10**9)
    hidden=extra-(flag+poor)*max(inc)/10**9
    assert hidden>0
    print('bad gate, clock exception',poor.b,flag.b)
    print('plain deduction, extra guaranteed via terminal mark',plain.a,hidden.a)
    return plain+hidden
if __name__=='__main__':
    charge=b.dynamics()
    dy=charge-check()
    assert dy>0
    print('dynamic upper',b.output(dy))
    b.price(dy)
