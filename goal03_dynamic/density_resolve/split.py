"""Separate the Wick orders of the trial vector and its stationary control."""
from receipt import save
from resolve import *
import rates as h
from functools import cache
modes={'free':None,'force':F('6.12938'),'flow':F('5.6321')}
X={tuple(map(int,k)):F(v) for k,v in json.loads((here/'blocks.json').read_text()).items()}
S2=h.two(True)
basis=[(i,d) for d in range(1,5) for i in range(1 if d==1 else 3)]
# Element types: 0 scalar, 1 H^i h_d, 2 Hh times H^i h_d,
# 3 J_i,d=D dot grad H^i h_d.
@cache
def pair(x,y):
    t,i,d=x
    z,j,g=y
    if t>z:return pair(y,x)
    if t==0:
        if z==0:return F(1)
        if z==1:return F(0)
        return S2[g,j+1]
    if t==1:
        if z==1:return S2[d,i+j] if d==g else F(0)
        if z==2:return X.get((3,0,j,i,g,d),F())
        if z==3:return X.get((3,1,j,i,g,d),F())
    if t==2:
        if z==2:return X.get((4,0,i,j,d,g),F())
        if z==3:return X.get((4,1,j,i,g,d),F())
    assert t==z==3
    if i>j:return pair(y,x)
    return X.get((4,2,i,j,d,g),F())

def prod(p,q):return sum(v*w*pair(k,l) for k,v in p.items() for l,w in q.items())
@cache
def data(mode):
    A=modes[mode]
    unit={(0,0,0):F(1)}
    V={(1,1,d):F(1,2) for d in range(1,5)}
    zero={**unit,(0,0,0):b,**{k:-v for k,v in V.items()}}
    trial=[unit]+[{(1,i,d):F(1)} for i,d in basis]
    phi=[zero]+[{(1,i,d):b,(1,i+1,d):eta,(2,i,d):F(-1,2)} for i,d in basis]
    phi+=[{(3,i,d):F(1),(1,i+1,d):F(-1)} for i,d in basis]
    if A is not None:phi.append({**V,(0,0,0):-A})
    trial+=[{} for _ in range(len(phi)-len(trial))]
    a=[prod(unit,p) for p in phi]
    d=[[prod(t,p) if j<=len(basis) else F(0) for j,p in enumerate(phi)] for t in trial]
    e=[[prod(p,q)-a[i]*a[j] for j,q in enumerate(phi)] for i,p in enumerate(phi)]
    assert d==list(map(list,zip(*d))) and e==list(map(list,zip(*e)))
    return a,d,e

def pilot(mode):
    import numpy as np
    from scipy.optimize import minimize_scalar,brentq
    a,d,e=[np.array(z,dtype=float) for z in data(mode)]
    N=len(a)
    K=1/np.sqrt(np.diag(e))
    a=a*K;d=d*K*K[:,None];e=e*K*K[:,None]
    def best(E,show=False):
        s=float(C-1)+E/float(R)
        q=float(b*C)-float(ell)*E
        def coef(t):
            f=s/(1-t)*e+q/t*d
            v=np.linalg.solve(f,a)
            if mode!='free' and v[-1]<0:v=np.r_[np.linalg.solve(f[:-1,:-1],a[:-1]),0]
            return v
        def obj(t):return 1-a@coef(t)
        optimum=minimize_scalar(obj,method='bounded',bounds=(1e-12,1-1e-12),options={'xatol':1e-12})
        if not show:return optimum.fun
        v=coef(optimum.x)
        v/=v[0]*K[0]
        print(mode,E,optimum.fun,optimum.x,a@v,v@d@v,np.sqrt(v@e@v))
        w=[format(x,'.12g') for x in v*K]
        print(w)
        return w
    y=brentq(best,50,3000)
    return best(y,True)

choice=['1','10.6020779027','-1584.5970115','20.090162653','-0.13260864064',
        '-0.0862430449483','0.00382531830688','-1.69896905132e-05',
        '-0.0699042602087','0.000769624464185','4.79869210319e-07',
        '-206.71994202','-91.8991120857','-0.550615430359','-0.0509091606446',
        '-0.272315718109','9.29322696135e-05','-5.92717826473e-06',
        '-0.389607802019','-0.000612284007123','3.05038706904e-06']

def verify():
    a,d,e=data('free')
    n=len(a)
    v=list(map(F,choice))
    assert len(v)==n
    def bilinear(t,x=v,y=v):return sum(s*r*w for s,row in zip(x,t) for r,w in zip(y,row))
    z=sum(s*t for s,t in zip(v,a))
    p2=bilinear(e)
    q=bilinear(d)
    result=certify(z,q,p2)
    assert F(result['E'])<F('542.246')
    # The following is an independent consequence for the same stationary law.
    # V-Lambda L h has mean gamma[V-Lambda L h] plus a centered L2 residual.
    controls=['-332.653402','4437.21069','-68.3500649','.265170184',
              '-.185292085','-.00376716995','.0000118537736',
              '-.260773813','-.00198040648','.00000440250681']
    y=[F(1)]+[F(0)]*len(basis)+list(map(F,controls))
    v_upper=b-sum(s*t for s,t in zip(y,a))+sqrt_up(bilinear(e,y,y))*F(result['sigma'])
    assert v_upper<F('3.99008')
    # Check the Gaussian divergence identity separately for every pair
    # of trial degrees and powers, including the linear-rate degeneracy.
    for i,k in basis:
        for j,l in basis:
            assert pair((3,i,k),(1,j,l))+pair((3,j,l),(1,i,k))==pair((2,i,k),(1,j,l))
    # Optional one-sided controls. At the displayed coefficients the right
    # derivative of a-p*s with respect to t at 0 is -A-s*cov(P,V)/p.
    # Report the cutoff for the admissible A, not an optimality claim.
    assert e[0][0]>0
    cov=sum(w*x for w,x in zip(v,e[0]))
    assert cov>0
    cutoff=cov*F(result['sigma'])*sqrt_up(1/p2)
    assert cutoff<F('3.252')
    return dict(basis=basis,coefficients=choice,upper=result,V_control=controls,V_upper=up(v_upper),cutoff_diagnostic=up(cutoff))

if __name__=='__main__':
    import sys
    if '--pilot' in sys.argv:
        for mode in modes:pilot(mode)
    else:
        out=json.dumps(verify(),indent=1)+'\n'
        print(out,end='')
        save('split.json',json.loads(out))
