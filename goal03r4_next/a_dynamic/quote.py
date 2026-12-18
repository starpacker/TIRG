"""Final bounded supports with a terminal hidden scalar perturbation."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
import cells
import bounded as b
from mpmath import iv
iv.dps=50
here=Path(__file__).resolve().parent
R=iv.mpf
def check():
    cells.guarantee()
    for i in range(len(cells.plain)):cells.prove(i)
    assert b.q*R('1.12')<1
    assert 1/b.a>iv.log(2)
    raw=(here/'counts.txt').read_text('utf8').splitlines()
    blocks=[row.split() for row in raw if row.startswith('block ')]
    assert len(blocks)==16
    assert [int(t[1]) for t in blocks]==list(range(16))
    assert len(set(t[3] for t in blocks))==16
    count=[int(i) for i in raw[-2].split()[1:]]
    assert [sum(int(t[j]) for t in blocks) for j in range(7,18)]==count
    p=[R(int(i))/10**9 for i in raw[-1].split()[1:]]
    assert len(count)==len(p)==len(cells.plain)==len(cells.terminal)==11
    for j,x in enumerate(p):
        y=R(count[j])/2**18
        assert 0<x<y
        assert 2**18*(y*iv.log(y/x)+(1-y)*iv.log((1-y)/(1-x)))>32
    risk=11*iv.exp(-32)
    assert risk<R('1.4e-13')
    poor=R('4e-9')
    flag=b.cert.pi_tail(6)
    assert flag<R('.0001072')
    lo=sum(x*k for x,k in zip(p,cells.plain))/10**9
    inc=[j-i for i,j in zip(cells.plain,cells.terminal)]
    extra=sum(x*k for x,k in zip(p,inc))/10**9
    rebate=16*(lo-poor*max(cells.plain)/10**9)
    hidden=extra-(flag+poor)*max(inc)/10**9
    assert hidden>0
    print('bad gate, clock exception, added failure',poor.b,flag.b,risk.b)
    print('plain deduction, additional hidden deduction',rebate.a,hidden.a)
    return rebate+hidden
def run():
    charge=b.dynamics()
    dy=charge-check()
    assert dy>0
    x=json.loads((here.parent/'first_bounds.json').read_text('utf8'))
    j=json.loads((here.parent/'joint_fiber/price.json').read_text('utf8'))
    D=b.r(x['Dv_upper'])-b.a*(R('.000262754')-dy)
    js=D/b.a+R('1.07')*b.r(j['S_upper'])
    print('bounded dynamic, mixed JS',b.output(dy),b.output(js))
    b.price(dy)
if __name__=='__main__':
    assert __debug__
    run()
