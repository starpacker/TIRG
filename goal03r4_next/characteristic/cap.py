"""Population tail of the capped posterior. Reference changes only six proposal coordinates."""
from itertools import product
from math import factorial,ceil
from pathlib import Path
import sys
from mpmath import iv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/stacked_clock'))
import intervals
iv.dps=55
R=iv.mpf
def geometry():
    for third in ((1,2),(-2,-1)):
        modes=((1,0),(1,1),third)
        resonance=[]
        for row in product(range(-4,5),repeat=3):
            if sum(map(abs,row)) not in (2,4):continue
            if all(sum(a*k[j] for a,k in zip(row,modes))==0 for j in range(2)):resonance.append(row)
        assert resonance==([(-1,2,-1),(1,-2,1)] if third==(1,2) else [])
def prior():
    q=[1+9*sum(x*x for x in m) for m in product(range(-3,4),repeat=3) if sum(x*x for x in m)<=9]
    assert len(q)==123
    Z=sum(R(1)/v for v in q)**2/8
    diff=-sum(iv.log(R(v+2)*(1-R(v+2)/2000)/v) for v in q)/2
    assert Z<R('2.172')
    print('prior log ratio bound',float((6+diff+Z).b))
    return 6+diff+Z
def screen(U,r,lam,x,c):
    penalty=sum((iv.sqrt(R(y-w)/10)-iv.sqrt(R(b-a)))**2
        for a,b,w,y in zip(intervals.grid,intervals.grid[1:],intervals.levels,intervals.levels[1:]) if b<=r)
    assert r in intervals.grid
    y=R(r)+2*iv.sqrt(R(r)*c)
    p=16*iv.exp(R('2.172')-lam)+iv.exp(-R(x))
    assert p<iv.exp(-R(r))
    bad=iv.exp(-(iv.sqrt(-iv.log(p))-iv.sqrt(R(r)))**2)+iv.exp(-penalty)
    bad+=3*R('1.1e-72')+4*(iv.exp(-penalty)+iv.exp(-R(c)))
    assert R(16)**(R(4)/3)<41
    for arm,T in [('A',R(45)/14),('B',R(5)/2)]:
        budget=16*iv.sqrt(T)*(R(24*lam+41)**(R(3)/2))/144000
        raw=U+17*iv.log(2)+budget+2*iv.sqrt(budget*x)+y
        # Optional variance inflation of the six observed coordinates in reference only.
        s=iv.sqrt((budget/102)**2+budget/51)+budget/102
        logcap=U+17*iv.log(2)+51*iv.log(1+s)+budget/s+y
        print(arm,'unmodified log cap, reference variance inflation factor',float(raw.b),float((1+s).b))
        cap=ceil(float(logcap.b))
        assert logcap<cap
        print(arm,'clock, quartic, mgf, active, mean mismatch budget upper',r,lam,x,c,float(budget.b))
        print('ln cap upper, decimal log, residual width upper, J width via 270x',cap,float((R(cap)/iv.log(10)).b),float((4*bad).b),float((1080*bad).b))
    return bad
if __name__=='__main__':
    geometry()
    U=prior()
    for args in ((6,70,65,30),(8,90,85,38),(14,128,123,52),(330,1020,1015,166)):
        screen(U,*args)
