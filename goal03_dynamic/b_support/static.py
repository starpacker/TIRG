"""Invert exactly the same frozen product event for both prices, and re-integrate ranks."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys,json
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[1]
cold=root/'goal03r3/cold'
sys.path.insert(0,str(cold))
import check as c
from fee import out
assert __debug__ and c.N==180224 and c.qcode==[3795,3677,3575,3440,3215]
assert c.dd==['.00105006','.00125120','.00355730'] and c.dx==['.010521','.079245','.155744']
def upper(x):
    return F.from_float(float(np.nextafter(float(x.b),np.inf)))
def product(b):
    # Round t_i = b_i/2.5 up on a dyadic grid, then use integer powers only.
    # A geometric upper bound pays the complete positive logarithm remainder.
    scale=1<<36
    assert b.shape==(c.N,) and (b>=0).all() and (b<=2).all()
    vals=[]
    for x in b:
        a,d=float(x).as_integer_ratio()
        vals.append(-((-a*scale*2)//(d*5)))
    assert max(vals)*100<81*scale
    order=32
    powers=vals
    t=F()
    for j in range(1,order+1):
        t+=F(sum(powers),j*scale**j)
        powers=[a*b for a,b in zip(powers,vals)]
    t+=F(sum(powers)*100,19*(order+1)*scale**(order+1))
    x=(t+F('9.5'))/c.N
    assert 0<x<1
    return F(5,2)*x*(1-x/2+x*x/6)
def tail(cap,r):
    assert r.shape==(49,5) and (r>0).all()
    x0=F.from_float(float(r[-1,0]))
    assert x0>2
    parts=sorted((F.from_float(float(a)),upper(c.tail(q+125*j))) for j,row in
        enumerate(r[:-1],1) for a,q in zip(row,c.qcode))
    p=cap/2
    s=F(2)
    finite=F()
    for x,v in parts:
        if x>x0:break
        if x>s:
            finite+=p*(x-s)
            s=x
        p=min(v,p)
    finite+=p*(x0-s)
    z=c.I('9.795')
    far=x0*upper(16*c.iv.exp(-z*z/2)/(6*z*(z-c.I('2.5'))*c.iv.sqrt(2*c.iv.pi)))
    return finite,far
def price(path):
    with np.load(path) as f:
        cap=product(f['cap'])
        mid,far=tail(cap,f['rank'])
    loss=cap+mid+far
    assert F('0.0029781580234566')<F(4485224640,1506039842303)
    lower=F('.0029781580234566')-loss
    return dict(cap=out(cap),finite=out(mid),far=out(far),loss=out(loss),lower=out(lower,True))
def run(prior):
    r=c.risks()
    assert max(r['union'])<.000628633
    result={}
    for label,path in [('1',cold/'guard.npz'),('1/4',root/'goal03r22/partial.npz')]:
        doc=price(path)
        item=dict(archive=doc)
        if not prior:
            new=price(here/('whole.npz' if label=='1' else 'quarter.npz'))
            item['current']=new
        result[label]=item
    return result
if __name__=='__main__':print(json.dumps(run('--prior' in sys.argv),indent=1))
