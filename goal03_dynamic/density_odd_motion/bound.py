"""Analytic one-cell integration of a signed two-semigroup remainder."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil,factorial as fac
import sys,json
root=Path(__file__).resolve().parent
def load(name):return json.loads((root.parent/(name+'.json')).read_bytes())
def out(x):
    assert x>=0
    grid=10**21
    v=ceil(x*grid)
    return f'{v//grid}.{v%grid:021d}'
def sq(x,up=True):
    assert x>=0
    d=10**29
    r=isqrt(int(x*d*d))
    return F(r+int(up and r*r<x*d*d),d)
def exp(x,up):
    assert 0<=x<1
    return sum((-x)**i/fac(i)for i in range(20+int(up)))
def ramp(Q,t,up):
    # integral over w+u<=t of exp(-Q(t-u-w)) du dw
    return (t*Q-1+exp(t*Q,up))/Q**2
def caps(N=512):
    # Phi(m)=sum m^i/(2i+1), 0<=m<=1.
    C=[F(i,100)for i in (100,101,102,104,106,110,120,130,150,200)]
    L={c:F()for c in C}
    for j in range(N):
        w=F(j,N)
        y=sum(w**i/(2*i+1)for i in range(28))
        a=sq(y,False)
        for c in C:
            b=sq(y-1/c,False)
            val=4*F(j+1,N)/(a+b)**2
            if val>L[c]:L[c]=val
    return {c:F(out(sq(x)))for c,x in L.items()}
U=load('density_prefix_joint/moments')['U']
cent=F(U['centroid'])
third=F(U['third'])
delta=F(load('density_prefix/tail')['delta'])
P4=F(load('density_hodge_second/checked')['P']['L4'])
Q2=F(load('density_hodge_product/checked')['Q'])
h=F(1,250)
def prices(f2,f4):
    raw=cent*f2**2+sq(delta)*f4**2
    z=min([(raw,F())]+[((cent+b)*f2**2+sq(4*third/(27*b))*f4**2,b)for n in range(1,100)for b in [F(n,10)]])
    return (sq(z[0])+P4*f4)**2/2,Q2*f4**2*sq(F(1,2)),z[1]
def cell(k,i,src,L):
    a=h*F(7-i,8)
    b=h*F(8-i,8)
    q=F(k)+F('2.974')
    E=ramp(q,b,True)-ramp(q,a,False)
    E2=ramp(2*q,b,True)-ramp(2*q,a,False)
    r1=(b**3-a**3)/6
    r2=F(4,15)*(b**2*sq(b)-a**2*sq(a,False))
    joint=E*F(src['odd']['mu'])
    base=E*(F(src['direct']['mu'])+F(src['reverse']['mu']))
    candidates=[]
    for tag in ['direct','reverse']:
        x=src[tag]
        D,G,t=prices(F(x['mu']),F(x['mu4']))
        y,c=min((2*sq(E2*(c*r1*D+p*r2*G)),c)for c,p in L.items())
        candidates.append((joint+y,tag,c,t,y))
    w,tag,c,t,y=min(candidates)
    return dict(total=out(min(base,w)/(2*h)),plain=out(base/(2*h)),same=out(joint/(2*h)),
                switch=out(y/(2*h)),tag=tag,c=str(c),clip=str(t))
def run():
    L=caps()
    rows={};totals={}
    for k,D in load('density_odd_force/checked').items():
        assert len(D)==8
        rows[k]=[cell(int(k),i,U,L)for i,U in enumerate(D)]
        totals[k]={i:out(sum(F(r[i])for r in rows[k]))for i in ('total','plain','same','switch')}
    assert sorted(totals)==['18','45','9']
    full={i:out(sq(2*sum(F(v[i])**2 for v in totals.values())))for i in ('total','plain','same','switch')}
    return dict(full=full,by_shell=totals,sqrt_lambda={str(c):out(x)for c,x in L.items()},rows=rows)
if __name__=='__main__':
    ans=run()
    print(ans['full'],ans['by_shell'])
    if '--store'in sys.argv:
        with (root/'checked.json').open('x')as f:json.dump(ans,f,indent=1);f.write('\n')
    else:assert ans==load('density_odd_motion/checked')
