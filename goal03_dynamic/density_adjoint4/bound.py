"""Exact matrix action for the affine subspace correction. Only the proposal uses LAPACK."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
from math import ceil,isqrt
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_outer'))
import signed as s
def up(x):
    v=ceil(x*10**16)
    return ('-'if v<0 else '')+str(abs(v)//10**16)+'.'+str(abs(v)%10**16).zfill(16)
def root(x):
    assert x>=0
    return F(isqrt((x*10**44)//1)+1,10**22)
def check(space,solve):
    m=s.read('density_adjoint4/fixed')
    X=10**18
    k=F('43.27802432937124')/144
    ell=1-F('.632310375')-k
    src=s.read('density_compensate/energy')
    assert k*144==F(src['b']) and 1-ell-k==F(src['eta'])
    rhs=m['rhs']
    widths=m['radii']
    assert len(rhs)==len(widths)==7959 and min(widths)>=0
    y=s.propose(space,[[q*10**10 for q in rhs]])[0] if solve else s.read('density_adjoint4/answer')
    assert len(y)==7959 and max(map(abs,y))<9*X and all(type(v)==int for v in y)
    z=s.exact_mv(space,[y])[0]
    beta=1<<40
    quad=F(sum(v*t for v,t in zip(y,z)),X*X*beta)
    er=F(sum((abs(a*10**6-c)+e*10**6)**2 for a,c,e in zip(rhs,z,widths)),(beta*X)**2)
    error=root(er)
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    correction=(root(quad)+error*root(1/floor))**2
    total=correction+F(m['direct'])
    a=total/(4*k*ell)
    return dict(alpha=str(ell/k),direct=m['direct'],quadratic=up(quad),linear_residual=up(error),inverse=up(correction),
                total=up(total),tail_energy=up(a),solution_scale=X),y
if __name__=='__main__':
    result,y=check(Path(sys.argv[1]),'--solve'in sys.argv)
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        for name,data in [('bound',result),('answer',y)]:
            with (base/(name+'.json')).open('x',encoding='ascii')as f:json.dump(data,f,indent=1 if name=='bound'else None);f.write('\n')
    else:assert result==s.read('density_adjoint4/bound')
