"""Odd kinetic cross term of the genuine interaction under the passive Gibbs law."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from mpmath import iv
R=iv.mpf
here=Path(__file__).resolve().parent
def rr(x):return R(x.numerator)/x.denominator
def costs():
    path=here.parents[1]/'research030/independent.py'
    code=path.read_text('utf-8-sig').split('for r in (0,4):')[0]
    assert "F('114.24')" in code
    ctx={'__file__':str(path)}
    exec(code,ctx)
    Q,den=ctx['K'],ctx['grid']
    d={k:F(v,den) for k,v in ctx['d'].items()}
    assert len(Q)==123 and all(0<v<=1 for v in d.values())
    assert Q[(0,0,0)]==1
    triples=[]
    for i,j in product(Q,repeat=2):
        l=tuple(-x-y for x,y in zip(i,j))
        if l in Q:
            triples.append((F(Q[i]+Q[j]+Q[l]-3,6),d[l]/(Q[i]*Q[j]*Q[l])))
    def norm(r,q):
        c=max(abs(q*x-r*(3*y-F('3.36'))) for x in (0,F('.24')) for y in (F('3.33'),F('3.37')))
        s=6*sum((q*k-r)**2*u for k,u in triples)
        return iv.sqrt(rr(s+c*c))
    mean=norm(F('1.88'),1)
    slope=norm(1,0)
    offset=R('.092')**3/R('.12')*iv.sqrt(rr(d[(0,0,0)]))
    total=mean+R('.4')*slope+offset
    print('cubic triples, center, derivative, offset, total',len(triples),mean.b,slope.b,offset.b,total.b)
    return total.b
if __name__=='__main__':
    iv.dps=48
    costs()
