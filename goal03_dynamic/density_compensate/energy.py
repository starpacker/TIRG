"""Updated stationary form with the same ten Wick directions and rank-144 cutoff."""
from pathlib import Path
import json,sys
work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parent/'density_resolve'))
import split as r
from split import F,sqrt_up,up
def load(name):return json.loads((work/(name+'.json')).read_bytes())
R,C=144,F('1.02')
eta=F(load('candidate')['lam'])/2
b=-(-(1-eta)*F(load('field')['I_upper'])*10**14//1)/F(10**14)
assert b>=(1-eta)*F(load('field')['I_upper'])
ell=1-eta-b/R
assert ell>0
r.b=b
r.eta=eta
r.data.cache_clear()
def solve():
    import numpy as np
    from scipy.optimize import minimize_scalar,brentq
    a,d,e=[np.asarray(v,dtype=float) for v in r.data('free')]
    h=1/np.sqrt(np.diag(e))
    a=a*h;d=d*h*h[:,None];e=e*h*h[:,None]
    def best(E,return_x=False):
        s=float(C-1)+E/R
        q=float(b*C)-float(ell)*E
        def x(t):return np.linalg.solve(s/(1-t)*e+q/t*d,a)
        def obj(t):return 1-a@x(t)
        opt=minimize_scalar(obj,method='bounded',bounds=(1e-10,1-1e-10),options={'xatol':1e-11})
        if not return_x:return opt.fun
        v=x(opt.x)*h
        return [format(t,'.14g')for t in v/v[0]]
    E=brentq(best,10.,float(b*C/ell)*.99999)
    return best(E,True)
def compute():
    a,d,e=r.data('free')
    x=list(map(F,load('test')))
    assert len(x)==len(a) and x[0]==1
    mu=sum(z*v for z,v in zip(a,x))
    D=sum(v*w*z for v,row in zip(x,d)for w,z in zip(x,row))
    p2=sum(v*w*z for v,row in zip(x,e)for w,z in zip(x,row))
    p=sqrt_up(p2)
    A=ell*R+p*p/D
    B=mu*p/D
    T=mu*mu/D-b*C-ell*R*(C-1)
    sigma=(B+sqrt_up(B*B-A*T))/A
    assert D>0 and T<0 and mu>p*sigma and A*sigma>B and A*sigma*sigma-2*B*sigma+T>0
    E=R*(sigma**2-(C-1))
    def budget(k):
        t=(1+k)/(1-eta)
        c0=t*(b-mu**2/D)+R*(C-1)
        c1=2*t*mu*p/D
        c2=t*(b-p2/D)-R
        point=sigma if c2>=0 else min(sigma,-c1/(2*c2))
        return up(c0+c1*point+c2*point**2)
    return dict(b=up(b),eta=up(eta),ell=str(ell),a=up(mu),d=up(D),p=up(p),sigma=up(sigma),energy=up(E),
        budgets={str(k):budget(F(k,100)) for k in range(0,51,2)})
if __name__=='__main__':print(json.dumps(solve()if '--solve'in sys.argv else compute(),indent=1))
