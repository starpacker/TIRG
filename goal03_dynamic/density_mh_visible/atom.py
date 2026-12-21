"""Orthogonal combination with a centered, physically coalesced rejection atom."""
from exact import *
import json
from bisect import bisect
def fmt(x):
    n=10**21
    a=-(-x.numerator*n//x.denominator)
    return str(a//n)+'.'+str(a%n).zfill(21)
def tangent(t):
    # phi(t)-t Phi(-t) = phi(0) [e^-t?/2 + t integral_0^t e^-x?/2 dx] - t/2
    a=F(1);b=F(0)
    for k in range(65):
        b+=a*(1+t*t/(2*k+1))
        a*=-t*t/(2*(k+1))
    S=10**20
    # 0.398943 by pi >3.14159
    upper=b*F('.398943')-t/2
    return F(-(-upper.numerator*S//upper.denominator),S)
def intervals(n=4096):
    # Lattice of tangents. Any one tangent suffices. Midpoint picks a good one.
    T=[F(i,40)for i in range(161)]
    E=list(map(tangent,T))
    assert all(x>0 for x in E)
    # Nearest intersections of adjacent lines, all nonnegative slopes.
    knots=[40*(x-y) for x,y in zip(E,E[1:])]
    assert all(x>=y for x,y in zip(knots,knots[1:]))
    choices=[-k for k in knots]
    brackets=[]
    for i in range(1,n//2):
        r=F(2*i+1,2*n)
        j=bisect(choices,-r)
        for h in (i,i+1):
            v=F(h,n)
            brackets.append((v,(v*T[j]+E[j])**2/v))
    # For r<1/n use r*2 log(1/r) <= 18/n, n=4096.
    assert n==4096
    return [(F(0),F(18,n))]+brackets
costs={"base":(F('5.11025211850e-7'),F('5.606847934141e-6'),F('6.117873145990e-6')),
       "affine":(F('.000000492891297104'),F('.000005187507928026'),F('.000005680399225129'))}
def frontier(vals,k):
    delta=F(k,1000)
    x,r=max(((1-delta)*h/(delta+(1-delta)*v),v)for v,h in vals)
    return dict(delta=delta,multiplier=1+x,worst_r=r,P2={key:fmt((1+x)*(A+delta*R))for key,(A,R,C) in costs.items()})
def result():
    vals=intervals()
    table=[frontier(vals,k)for k in range(35,151,5)]
    best={}
    for key in costs:
        row=min(table,key=lambda row:F(row["P2"][key]))
        best[key]=dict(delta=fmt(row['delta']),multiplier=fmt(row['multiplier']),P2=row["P2"][key],Pnorm=fmt(rt(F(row["P2"][key]))))
    return dict(best=best,columns=[{k:(v if k=='P2'else fmt(v))for k,v in row.items()}for row in table])
if __name__=='__main__':
    data=result()
    print(data['best'])
    p=here/'gate.json'
    if '--write'in sys.argv:
        with p.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(p.read_bytes())==data
