"""Recheck every directional support, plus all integer mixed powers through order 14."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json
import supports
import angles as z
assert __debug__
def run():
    data=json.loads(json.dumps(supports.run()))
    assert data==z.planes
    n=0
    for p in range(2,15,2):
        for i in range(p+1):
            for j in range(p-i+1):
                for k in range((p-i-j)//2+1):
                    a=p-i-j-2*k
                    v=z.mixed(p,a,j,k,i)
                    # The function never uses a zero bound for any nonzero total power.
                    assert v>0
                    q=z.choose(p,F(i,2),F(j+2*k,2),F(k))
                    val=F(1)
                    m=z.monomials(p)
                    d=F(j+2*k,2)
                    e=F(k)
                    for l,r in q:
                        assert r>=0
                        d-=r*m[l][0];e-=r*m[l][1]
                        val*=z.power(m[l][3],r)
                    assert d>=0 and sum(r for _,r in q)==1
                    val*=z.power(F(81) if e>=0 else F(1,9),abs(e))
                    if i and d:val*=z.power(i/(i+2*d),F(i,2))*z.power(2*d/(i+2*d),d)
                    assert val<=v
                    n+=1
    result={k:len(v) for k,v in data.items()}
    return dict(verified=result,integer_cases=n)
if __name__=='__main__':print(json.dumps(run(),indent=1))
