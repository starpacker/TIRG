"""Transfer deterministic reverse KL to direction KL of each five-frame camera."""
from pathlib import Path
import sys
from fractions import Fraction as F
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(here.parent/'gate_fix'))
from lines import model as m
import low
from posterior import certify
iv=m.iv
R=m.R
def far():
    # Continuous paths use the radial moment continuation from 131.
    phi=lambda z:iv.exp(-z*z/2)/iv.sqrt(2*iv.pi)
    upper=lambda z:phi(z)/z
    lower=lambda z:phi(z)*z/(1+z*z)
    x=R('38.4')
    w=iv.sqrt(iv.sqrt(10**7*R('.94')*x/64))
    z=R('3.99')+(w-R('15.66'))/R('1.87')
    c=R('1.87')/(w*z)
    p=R(94)/6*4*(c+3*c**2+6*c**3+6*c**4)*upper(z)
    assert z>21 and p<lower(R(20))
    assert R(11)*81**2/10**7<R('.009')
    assert 2*64*R('.009')*129**2*iv.sqrt(2*upper(20-iv.sqrt(2*x)))<R('1e-9')
def affinity_A(delta):
    src=(here.parent/'visible/occupancy.py').read_text('utf-8-sig')
    args={'R':R,'iv':iv}
    exec(src[src.index('def cover'):src.index('def price')],args)
    args['cover'](*map(R,('.438413','1.559972','3.041501','4.23635')))
    a,b=R('.000297750633'),R('.000013128928')
    fixed=R('.438413')*a+(1-R('.438413'))*b
    return (R('4.23635')*delta+fixed).b
def affinity_B(delta):
    iv.dps=70
    for j in range(250,400):
        t=F(64*j,100000)
        x,y,u,v,z=next(r for r in low.law.grid if r[0]<=t<=r[1])
        c=10**36*(u+(v-u)*(t-x)/(y-x))
        m.EX[j]=-(-c.numerator//c.denominator)
    p=m.select()
    assert all(i<j for (i,_,_),(j,_,_) in zip(p,p[1:]))
    assert min(m.EX)==250
    lines=m.profiles([m.option(*t)[:2] for t in p])['affinity']
    ans,j=min(((c*delta+b).b,j) for j,(c,b) in lines.items())
    print('B selected index',j)
    return ans
if __name__=='__main__':
    far()
    D,J=certify()
    a=affinity_A((1-iv.exp(-D)).b)
    print('continuous A',a,flush=True)
    b=affinity_B((1-iv.exp(-J)).b)
    print('continuous B',b,flush=True)
    assert a<R('.003625176') and b<R('.083606088')
