"""A fractional power of the same product statistic controls the *uncapped* cost."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,sys
here=Path(__file__).resolve().parent
def read(k):return json.loads((here.parent/(k+'.json')).read_bytes())
assert __debug__
a=F('.060')
bp=F('.00228')
br=F('1.08')
ymax=F('1.2')
b2=F('90.6')
p=F(3,2)
def bounds(e,k):
    assert 0<e<=F('.16') and k>0
    c=F('.24')+(F('.16')-e)*F('2.974')
    return (1+k)/(4*c),(1+1/k)/(4*c*(4*e)**2)
def loss(t,y,r):
    d=t-a
    return 359*(t**2-t**3/3)-d*y*b2-d**2/(4*bp)-4*d**3*r**3/(27*br**2)
def deriv(t,y,r):
    d=t-a
    return 359*(2*t-t*t)-y*b2-d/(2*bp)-4*d**2*r**3/(9*br**2)
def controls(l,u,e,k):
    y,r=bounds(e,k)
    assert y<=ymax
    return [loss(l,y,r),loss(l,y,r)+(u-l)*deriv(l,y,r)/3,
            loss(u,y,r)-(u-l)*deriv(u,y,r)/3,loss(u,y,r)]
def suggest(t):
    # Fit a local Young splitting. All four Bernstein controls checked separately.
    best=None
    for j in range(20,161):
        e=F(j,1000)
        c=F('.24')+(F('.16')-e)*F('2.974')
        limit=ymax*4*c-1
        if limit<=0:continue
        y0=float(b2/(4*c))
        z=4*float(t-a)**2/(27*float(br)**2*(float(4*c)*float(4*e)**2)**3)
        w=(3*z/y0)**.5
        k=min(F(round((w+(w*w+4*w)**.5)*5.e5),10**6),limit)
        if k<=0:continue
        y,r=bounds(e,k)
        price=float(y*b2)+float(4*(t-a)**2*r**3/(27*br**2))
        if best is None or price<best[0]:best=price,e,k
    return best[1:]
def pieces(l=a,u=F(1),depth=0):
    m=(l+u)/2
    e,k=suggest(m)
    B=controls(l,u,e,k)
    if min(B)>0 and (u<1 or B[-1]>F(1,27)):
        yield list(map(str,(l,u,e,k)))
    else:
        assert depth<15,(l,u,B)
        yield from pieces(l,m,depth+1)
        yield from pieces(m,u,depth+1)
def up(x):
    from math import ceil
    n=ceil(x*10**24)
    return f'{n//10**24}.{n%10**24:024d}'
def run():
    if '--propose' in sys.argv:return list(pieces())
    margin=[]
    x=a
    for line in read('power_tail/params'):
        l,u,e,k=map(F,line)
        assert l==x<u<=1
        x=u
        B=controls(l,u,e,k)
        margin+=B
    assert x==1 and min(margin)>0 and B[-1]>F(1,27)
    assert F(1,27)**2>1/(359*p*p)
    old=read('static_tail/checked')
    n=old['n']
    # z_old=(7+sum(-log(1-J/359)))/n. Bound z_old by -log(1-cap_hi/359).
    cap=F(old['cap_interval'][1])
    old_z=cap/(359-cap)
    pay=359*(old_z-F(7,n)+F(7,n)/p)
    tail=old['tails']
    p4=F(old['same_statistic_inversion']['p4'])
    y=F(tail['Y'])*F('.96')/F('1.6')
    assert b2==151*F('.96')/F('1.6')
    charge=bp*p4/F('.96')**2+br*F('.000832')
    extra=ymax*y+F(tail['D'])
    total=(pay+charge)/(1-a)+extra
    tri=F('.00165')*(F(old['threshold'])-total)
    K=F('.72')*tri
    def low(x):return up(F(x*10**24//1,10**24))
    return dict(cells=len(margin)//4,smallest_control=low(min(margin)),
        power=str(p),a=str(a),bp=str(bp),br=str(br),ymax=str(ymax),
        product=up(pay),moment_price=up(charge),overshoot=up(extra),
        S_upper=up(total),T_upper='-'+low(tri),K00_lower=low(K))
if __name__=='__main__':print(json.dumps(run(),indent=1))
