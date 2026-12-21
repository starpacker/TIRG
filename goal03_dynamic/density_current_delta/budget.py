"""Complete the joint energy square, then restore the polarized trial."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_current_check'))
import station as s
assert s.here==home.parent/'density_current_check'
sys.path.insert(0,str(home.parent/'density_compensate_check'))
import score
assert __debug__
case='2'if '--new'in sys.argv else ''
def get(stem):return json.loads((home/(stem+case+'.json')).read_bytes())
def dump(stem,d):
    print(json.dumps(d,indent=1))
    p=home/(stem+case+'.json')
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert d==json.loads(p.read_bytes())
def account(coef):
    # Supply only the coefficients and their independent Wick second moment
    # to the existing stationary Fisher calculation. Always restore the prior input.
    old=s.h.u,s.h.U0
    sig=F(score.fetch('energy')['sigma'])
    try:
        s.h.u={(1,i,k):x for (k,i),x in zip(score.basis,coef[1:11])}
        s.h.U0=s.h.r.prod(s.h.u,s.h.u)
        s.weight.cache_clear()
        return s.account(sig)
    finally:
        s.h.u,s.h.U0=old
        s.weight.cache_clear()
def certify(coef):
    w=F(get('gram')['w'])
    b=F(get('form')['B_upper'])/2
    eta=F(get('gram')['lam'])/2
    R,C=score.cut()
    t=1/(1-eta);u=R-t*b
    assert u>0 and w>0
    a,d,p2=score.trial(coef,b,eta)
    z=a/(d+t*p2/u)
    assert z>0
    joint=R*(C-1)+t*(b-a*z)
    assert joint>0
    polar,ng,details=account(coef)
    shift=2*z*polar-z*z*ng
    U=joint+t*w*shift/2
    out=dict(coefficient=str(t*w/2),B=str(b*2),z_upper=s.up(z),residual_joint=s.up(joint),
             residual_N=s.up(2*joint/(t*w)),polar=details,shift=s.up(shift),
             J_plus_coefficient_N=s.up(U),N=s.up(2*U/(t*w)))
    return out
def suggest():
    # Floating search in a fresh interpreter. The certificate above uses
    # score.trial independently and does not require this suggestion.
    import numpy as np
    b=F(get('form')['B_upper'])/2
    eta=F(get('gram')['lam'])/2
    t=1/(1-eta);u=144-t*b
    r=s.h.r
    old=r.b,r.eta
    try:
        r.b,r.eta=b,eta
        r.data.cache_clear()
        a,d,e=[np.asarray(v,dtype=float)for v in r.data('free')]
        h=1/np.sqrt(np.diag(e))
        a=a*h;d=d*h*h[:,None];e=e*h*h[:,None]
        x=np.linalg.solve(d+float(t/u)*e,a)*h
        return [format(v,'.14g')for v in x/x[0]]
    finally:
        r.b,r.eta=old
        r.data.cache_clear()
if __name__=='__main__':
    if '--fit'in sys.argv:dump('test',suggest())
    else:dump('price',certify(list(map(F,get('test')))))
