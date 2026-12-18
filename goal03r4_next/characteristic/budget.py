"""Passive Gibbs and stopped-clock bounds on a Fourier torus. No movie evaluations."""
from pathlib import Path
import sys
from itertools import product
from math import prod,ceil,floor
import numpy as np
from mpmath import iv
top=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(top/'goal03r3/stacked_clock'))
import intervals
assert Path(intervals.__file__).resolve()==top/'goal03r3/stacked_clock/intervals.py'
R=iv.mpf
def upper(x):
    k=ceil(float(x.b))
    if k==float(x.b):k+=1
    assert x<R(k)
    return k
def radius():
    iv.dps=60
    assert intervals.levels[intervals.grid.index(14)]==1180
    q=[1+9*sum(x*x for x in m) for m in product(range(-3,4),repeat=3) if sum(x*x for x in m)<=9]
    assert len(q)==123
    Z=sum(R(1)/w for w in q)**2/8
    lam=R(128)
    # 30 real low-mode time coordinates, 5 fields in the quartic cutoff,
    # 24 two-sided DCT increment constraints, allow the larger value 60.
    logbound=lam-Z-iv.log(125)
    clock=sum((iv.sqrt(R(y-x)/10)-iv.sqrt(R(b-a)))**2
        for a,b,x,y in zip(intervals.grid,intervals.grid[1:],intervals.levels,intervals.levels[1:]) if b<=14)
    assert logbound>14 and clock>R('51.79')
    passive=iv.exp(-logbound)
    active=iv.exp(-clock)+iv.exp(-(iv.sqrt(logbound)-iv.sqrt(14))**2)
    tail=active+60*iv.exp(-72)+R('1.1e-72')
    print('Z log charge, passive, active, tail',*[float(z.b) for z in (Z,passive,active,tail)])
    h=R('.001')
    y=(24*lam)**(R(3)/4)
    B=[]
    for w,v in zip((10,19,46),('.000747','.000438','.000223')):
        u=[iv.sqrt(10*lam/w)]
        for j in range(1,5):
            z=1/iv.sin(j*iv.pi/10)**2
            u.append((iv.sqrt(4*h*lam*z)+h*iv.sqrt(10)*y/12)/(1-h*w/2))
        widths=[upper(x/iv.sqrt(R(v))+12) for x in u]
        print('precision, DCT scaled box radii',w,widths)
        B.extend(widths*2)
    return B,tail
def box(B,s):
    iv.dps=60
    # Trigger the first omitted frequency at least s into the Gaussian tail.
    W=[iv.pi/b for b in B]
    N=[upper(R(s)/w) for w in W]
    allcost=[1+R(b)/iv.sqrt(iv.pi) for b in B]
    excess=[]
    for n,w in zip(N,W):
        x=(n+1)*w
        excess.append(2*iv.exp(-x*x)/(1-iv.exp(-2*x*w)))
    E=iv.sqrt(prod(allcost)*sum(e/t for e,t in zip(excess,allcost)))
    slots=prod(2*n+1 for n in N)
    print('frequency budget',s,'L2 per side',E.b,'coefficients',slots)
    return E,slots
def certificate():
    assert __debug__
    B,t=radius()
    with np.load(top/'out/steady/anchor.npz') as f:
        var=f['var']
    print('calibrated raw variances',list(map(float,var)))
    assert np.all(var>np.array([.000747,.000438,.000223]))
    d,K=box(B,15)
    # Pricing below uses the fixed final width, not a selected optimum.
    eps=R('1e-20')
    assert d<R('7.04e-23') and t<R('4.53e-23')
    rho=R('.25')
    a=R('.93')
    deriv=iv.log((1+rho)/(1-rho))+2*rho/(1-rho*rho)
    cost=(123+(1+rho)*deriv)/(a-rho)**2
    assert deriv<R('1.05') and 2/(1-a*a)**2<270 and cost<270
    # Exact low-frequency values and exact outer evaluation for the screen.
    gamma=eps
    err=(1+rho)*eps/iv.sqrt(gamma)+(1+rho)/2*(eps/iv.sqrt(gamma)+iv.sqrt(gamma))
    shift=R('1.05')*eps+R('.134')*eps
    rem=err**2+4*t
    print('sqrt residual additive, trial shift, upper additive at no surrogate residual',err.b,shift.b,(270*rem+shift).b)
    lo=[]
    for b in B:
        n=R(b)/iv.pi*iv.sqrt(-2*iv.log(eps))-1
        i=floor(float(n.a))
        assert R(i)<n
        lo.append(i)
    print('Cartesian lower count for Gaussian magnitude test only',prod(2*i+1 for i in lo))
    # A streaming one-pass lower resource illustration, 10^15 free complex values/s.
    seconds=R(K)/10**15
    print('illustrative one-pass seconds',seconds.a)
if __name__=='__main__':certificate()
