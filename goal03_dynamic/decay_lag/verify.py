"""Verify each global cone and compare to the previous Q, with no sampling."""
from pathlib import Path
from fractions import Fraction as F
from math import prod,comb,ceil
from runpy import run_path
import json
from price import Q,tests
assert __debug__
here=Path(__file__).resolve().parent
g=run_path(str(here.parent/'tail_cv/verify.py'))
y,v,z,U,linear,convert,certify=[g[x] for x in ('y','v','z','U','linear','convert','certify')]
delta=F('.115')
def test(row):
    n,A,b,coef=row
    A,b=F(A),F(b)
    assert len(coef)==n+1 and F(coef[0])==1 and min(map(F,coef))>0
    W=sum(F(x)*y**(2*(n-i))*(delta*v)**i for i,x in enumerate(coef))
    def prove(p):
        if not p:return (0,0)
        a=[certify(convert(p,s,t)) for s in [1,-1] for t in [0,1]]
        return [sum(x for x,d in a),max(d for x,d in a)]
    report=[prove(U**n-W)]
    for k in [9,81]:
        J=n*(A*U**(n-1)-b*W)-linear(W,k)
        cost=48*W.diff(1)*J-v*(W.diff(0)+(6*z-F('.12')*k)*W.diff(1))**2
        report.append(prove(cost))
    return report
def old(n,a,l):
    return sum(comb(n,j)*F(l,250)**(n-j)*a[j]*prod(F('30.41')+4*k for k in range(j,n))
               for j in range(n+1))
def txt(x):
    k=ceil(x*10**14)
    return f'{k//10**14}.{k%10**14:014d}'
def run():
    checks=[dict(test=row,boxes_depth=test(row)) for row in tests]
    D=json.loads((here.parent/'strong_score/units.json').read_bytes())['Dminus2']
    out={}
    for key,data in D.items():
        a=list(map(F,data))
        out[key]={}
        for n in range(1,5):
            out[key][n]=[]
            for lag in range(1,5):
                oldq=old(n,a,lag)
                full=Q(n,a,lag)
                piece=Q(n,a,lag,lag-1)
                assert full<=oldq and full>=a[n] and piece<=oldq
                out[key][n].append(dict(lag=lag,prior=txt(oldq),full=txt(full),piece=txt(piece),
                                        ratio=txt(piece/oldq)))
    return dict(drift=checks,reverse=out)
if __name__=='__main__':print(json.dumps(run(),indent=2))
