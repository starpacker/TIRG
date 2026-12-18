"""Check torus alias, basis, hardware leg and kernel constants."""
import os,sys
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'gate_source'))
from engine import grid,idx,proj,wave,Q
from mpmath import iv as m
m.dps=65
def coordinate():
    M=0.
    for i,j,k in product(range(2),range(9),range(-3,4)):
        t=m.pi*(2*j+i)*abs(k)/9
        c=m.sqrt(2)*(m.cos(t) if k>0 else m.sin(t)) if k else m.mpf(1)
        err=abs(c-float(grid[i,j,k+3]))
        assert err<m.mpf('4e-15')
        M=max(M,float(err.b))
    S=[u for u in product(range(-3,4),repeat=3) if sum(t*t for t in u)<=9]
    H=[]
    assert len(wave)==len(S)==123
    for j,(x,y,z) in enumerate(S):
        assert (x,y,z)==tuple(wave[j]) and int(idx[j])==49*(x+3)+7*(y+3)+z+3
        assert Q[j]==1+9*(x*x+y*y+z*z)
        for l,v in enumerate([(1,0,0),(1,1,0),(1,2,0),(2,1,0)]):
            g=(x,y,z)
            terms=[0,0]
            if v==tuple(map(abs,g)):
                cnt=sum(a<0 for a in g)
                c=m.mpf(1) if l==0 else m.sqrt(m.mpf('.5'))
                terms[cnt%2]=c*(1 if cnt==0 else -1)
            for r,u in enumerate(terms):
                err=abs(m.mpf(float(proj[2*l+r,j]))-u)
                assert err<m.mpf('1e-15')
                H.append(float(err.b))
    print('max abs error grid, leg',M,max(H))
    sums=Counter(tuple(a+b for a,b in zip(u,v)) for u in S for v in S)
    trips=Counter()
    for k,p in sums.items():
        for j in S:trips[tuple(a+b for a,b in zip(j,k))]+=p
    assert max(sums.values())==123 and max(trips.values())==7009
    tr=[sum(int(q)**j for q in Q) for j in range(1,5)]
    assert tr==[6495,408471,28106151,2042004183]
    print('traces',tr,'K2, K3 maxima',max(sums.values()),max(trips.values()))
def constants():
    # Gaussian moments and deterministic field caps used by guards.py.
    n=F('11.1')
    b=F('.246')
    x=F('5.42')
    d=F('.001')*(82*x+n*x*F('29.35')/6)
    assert F(861)<x**4 and F(861)<F('29.35')**2
    assert n**2>=123 and F('3.331')**4>=123
    assert F('.001')*(82+n*n*x*x/6)<1
    M=n*x
    t=(x+F('3.331')*d)**4
    m=x*x
    assert t<66**2 and d*M+b<50
    d4=t+6*b*m+3*b*b
    d6=M*M*t+15*b*t+45*b*b*m+15*b**3
    d8=M**4*t+28*b*M*M*t+210*b*b*t+420*b**3*m+105*b**4
    assert d4<67**2 and d6<4200**2 and d8<270000**2
    assert M**4+6*b*M**2+3*b*b<3700**2
    assert 3*b*b>F('.4')**2
    print('T4^(1/2), T6^(1/2), T8^(1/2) numerical scales',*[float(z)**.5 for z in (d4,d6,d8)])
    h=F('.001')
    C=F('12.99')
    vf=h**4*F('816.942')+b*h*h-2*h**3*C
    cv=h*h*C-h*b
    assert 0<cv**2<b*vf and vf<F('.0005')**2
    assert h**4*2042004183+2*h*h*408471*cv>F('.0018')
    print('c²/(B v)',float(cv**2/(b*vf)))
if __name__=='__main__':
    assert __debug__
    constants()
    coordinate()
