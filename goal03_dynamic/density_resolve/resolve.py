"""Residual matrix for the shifted Gaussian resolvent."""
from receipt import save
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json
assert __debug__
here=Path(__file__).resolve().parent
I=F(json.loads((here.parent/'density_gauge'/'checked.json').read_text())['I_upper'])
eta=F(json.loads((here.parent/'density_gauge'/'candidate.json').read_text())['lam'])/2
b=(1-eta)*I
src=json.loads((here.parent/'density_band'/'checked.json').read_text())['source']
R,C=F(src['R']),F(src['C'])
ell=(1-eta)-b/R
assert R==133 and C==F('1.02') and ell>0
S={k:F(v) for k,v in json.loads((here/'rates.json').read_text()).items()}
def moment(pr):
    if not pr:return F(1)
    if len(pr)==1:return F(0)
    if len(pr)==2:return S['0'+str(sum(pr))]
    return S[''.join(map(str,sorted(pr)))]
def dot(p,q):return sum(a*z*moment(x+y) for x,a in p.items() for y,z in q.items())
def phi(i):
    if i<0:return {():b,(1,):F(-1,2)}
    return {(i,):b,(i+1,):eta,(1,i):F(-1,2)}
def matrices():
    basis=range(-1,3)
    a=[dot({():1},phi(i)) for i in basis]
    d=[[dot({(() if i<0 else (i,)):1},phi(j)) for j in basis] for i in basis]
    e=[[dot(phi(i),phi(j))-a[i+1]*a[j+1] for j in basis] for i in basis]
    assert d==list(map(list,zip(*d))) and e==list(map(list,zip(*e)))
    return a,d,e
def pilot():
    import numpy as np
    from scipy.optimize import minimize
    a,d,e=[np.array(m,dtype=float) for m in matrices()]
    print(a,d,e)
    for n in range(1,5):
        def marginal(u):
            v=np.zeros(4)
            v[0]=1
            v[1:n]=u/(100.**np.arange(n-1))
            d0=v@d@v
            p=np.sqrt(v@e@v)
            a0=a@v
            return a0,d0,p
        def f(u):
            a0,d0,p=marginal(u)
            ch=float(C-1)
            z=float(ell*R)
            y=float(b*C)
            # z(s^2-ch)+(a0-p s)^2/d0 - y
            A=z+p*p/d0
            B=a0*p/d0
            C0=a0*a0/d0-y-z*ch
            s=(B+np.sqrt(B*B-A*C0))/A
            if a0-p*s<=0:return float(b*C/ell)
            return float(R)*(s*s-ch)
        if n==1:
            print('initial',float(b*C/ell))
            continue
        x=minimize(f,-np.linalg.solve(e[1:n,1:n],e[1:n,0])*100.**np.arange(n-1),method='BFGS').x
        print('trial',x,marginal(x),f(x))

def up(x,n=15):
    y=-((-x.numerator*10**n)//x.denominator)
    return ('-' if y<0 else '')+str(abs(y)//10**n)+'.'+str(abs(y)%10**n).zfill(n)
def sqrt_up(x,n=30):
    assert x>=0
    a=F(isqrt((x.numerator*10**(2*n))//x.denominator)+1,10**n)
    assert a*a>x
    return a
def certify(a,d,p2):
    p=sqrt_up(p2)
    assert a>0 and d>0
    # f(s)=ell R s^2-b C-ell R(C-1)+(a-p s)_+^2/d. It is
    # strictly increasing beyond the larger root in the positive branch.
    A=ell*R+p*p/d
    B=a*p/d
    D=a*a/d-b*C-ell*R*(C-1)
    assert A>0 and D<0
    s=(B+sqrt_up(B*B-A*D))/A
    assert a>p*s and A*s>B and A*s*s-2*B*s+D>0
    E=R*(s*s-(C-1))
    return {k:up(x) for k,x in dict(a=a,d=d,p=p,sigma=s,Z=1+s*s,E=E).items()}
def check():
    a,d,e=matrices()
    cases=[]
    for choice in [('0.3908','0','0'),('0.157684','.00187333','0'),('.03444109','.004254453','-.000009078779')]:
        v=[F(1),*map(F,choice)]
        def bilinear(x):return sum(s*t*z for s,row in zip(v,x) for t,z in zip(v,row))
        stat=certify(sum(s*t for s,t in zip(v,a)),bilinear(d),bilinear(e))
        cases.append(dict(coefficients=choice,upper=stat))
    assert F(cases[-1]['upper']['E'])<F('1100.235')
    return dict(I=str(I),R=str(R),C=str(C),eta=str(eta),b=str(b),ell=str(ell),baseline=up(b*C/ell),cases=cases)
if __name__=='__main__':
    import sys
    if '--pilot' in sys.argv:pilot()
    else:
        out=json.dumps(check(),indent=1)+'\n'
        print(out,end='')
        save('checked.json',json.loads(out))
