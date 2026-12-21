"""Independent Sturm test for the polynomial remainder. Reproduce comparison with frozen movie."""
import cover as c
from math import lcm,gcd,comb
from fractions import Fraction as F
from functools import reduce
import json,sys
def primitive(coef):
    while coef and not coef[-1]:coef.pop()
    m=lcm(*(x.denominator for x in coef))
    p=[int(m*x)for x in coef]
    g=reduce(gcd,p,0)
    return [x//g for x in p]
def changes(xs):
    xs=[q>0 for q in xs if q]
    return sum(a!=b for a,b in zip(xs,xs[1:]))
def positive(pol,z):
    R=primitive(pol)
    S=primitive([j*t for j,t in enumerate(R)if j])
    signs=[];ends=[]
    while R:
        signs.append(sum(a*z.numerator**i*z.denominator**(len(R)-1-i)for i,a in enumerate(R)))
        ends.append(R[-1])
        if not S:break
        while len(R)>=len(S):
            d=R[-1]*(1 if S[-1]>0 else -1)
            n=len(R)-len(S)
            R=[u*abs(S[-1])for u in R]
            for j,a in enumerate(S):R[n+j]-=a*d
            while R and not R[-1]:R.pop()
        R,S=S,primitive([-w for w in R])
    assert signs[0]>0 and ends[0]>0 and changes(signs)==changes(ends)
def check(a,b,t,line,P,L):
    m=F('1.054842')
    if a==0:positive(P[:],-m)
    for s in [a,b]:
        p,d=line(s)
        p*=1000
        q=p*m+1000*(d+c.heat(r,t)-s*125*t*t)
        z=max(-m,-q/p)if p else -m
        g=P[:]
        g[0]-=q+q*q/(4*L)
        g[1]-=p+q*p/(2*L)
        g[2]-=p*p/(4*L)
        positive(g,z)
if __name__=='__main__':
    rows=json.loads((c.here/'checked.json').read_bytes())
    for tag,row in rows.items():
        r=F(tag)
        assert row==c.cover(tag,check)
    old=c.read('hist_poisson/movie')['movie']['fees']
    result={}
    for cam,rec in old.items():
        R=F(rec['four_JS_rate'])
        values={k:c.display(F('.016')*(R*F(v['JS'])+F(v['tail_rate'])))for k,v in rows.items()}
        result[cam]=dict(R=str(rec['four_JS_rate']),original=rec['KL_upper'],
                         cuts=values,upper=min(values.values()))
    print(result)
    f=c.here/'movie.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    else:assert result==json.loads(f.read_bytes())
