"""Rational certificate for the joint budget, preserving both positive remainders."""
from pathlib import Path
import sys,json
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'density_compensate_check'))
import score as s
from fractions import Fraction as F
assert __debug__
R,C=s.cut()
src=s.fetch('energy')
b=F(src['b']);eta=F(src['eta'])
assert eta==F(s.fetch('candidate')['lam'])/2
assert b>=(1-eta)*F(s.fetch('field')['I_upper'])
def scales(k):
    t=(1+k)/(1-eta)
    u=R-t*b
    assert t>0 and u>0
    return t,u
def check(w,k):
    t,u=scales(k)
    a,d,p2=s.trial(w,b,eta)
    # No root or sign approximation. Use z g, z psi in the completed squares.
    z=a/(d+t*p2/u)
    bound=t*(b-a*z)+R*(C-1)
    assert 0<bound<F(src['budgets'][str(int(k*100))])
    return dict(budget=s.ceiling(bound),t=str(t),u=str(u),z_upper=s.ceiling(z),
             center_norm_upper=s.ceiling(z*t/u*s.root(p2)))
def records():
    tab=json.loads((here0/'tests.json').read_bytes())
    assert list(tab)==list(map(str,range(0,17,2)))
    out={j:check(list(map(F,w)),F(int(j),100))for j,w in tab.items()}
    return out
if __name__=='__main__':
    d=records()
    p=here0/'checked.json'
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert d==json.loads(p.read_bytes())
    for j,v in d.items():print(j,v['budget'],v['center_norm_upper'])
