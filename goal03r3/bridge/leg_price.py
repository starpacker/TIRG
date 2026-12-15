"""Price all clipped norm tails from the two Gaussian dilation tables."""
from pathlib import Path
import sys
from fractions import Fraction as F
import numpy as np
import series as u
import leg_run as r
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'bridge_tail'))
import price as p
def integrate(T,h,k,power,anchors):
    levels=[]
    rays=[]
    for i,j,prob,q in anchors:
        a=F(float(h[i,j]))
        b=F(float(k[i,j]))
        scale=F(1455,1000) if power==2 else F(1)
        x=min(max(F(0),(scale*a)**power-T),(scale*b)**power)
        levels.append((x,prob))
        if j==len(r.radii)-1:
            y=(scale*b)**power
            levels.append((y,prob))
            d=18*power
            rays.append((y,y*d*prob/(8*(8+q)-d+1)))
    accum={}
    total=last=F(0)
    guard=F(1)
    for z,prob in sorted(levels):
        total+=guard*(z-last)
        accum[z]=total
        guard=min(guard,prob)
        last=z
    return min(accum[z]+extra for z,extra in rays)
def table(top,verbose=False):
    assert top.shape==(5,2,3,49)
    assert p.L==16 and p.N==r.N==4194304
    anchors=[]
    for i,rank in enumerate(r.ranks):
        q=p.certify(r.N,int(rank))
        for j,x in enumerate(r.radii):
            anchors.append((i,j,p.qfun(q+F(float(x)))[1],q))
    prices=[]
    for i in range(3):
        fees=[]
        for power in (2,4):
            vals=[integrate(F(float(z))**power,top[:,0,i],top[:,1,i],power,anchors) for z in u.grid[i]]
            upper=[np.nextafter(float(f),np.inf) for f in vals]
            fees.append(upper)
            if verbose:print('DGA'[i],power,*('%.9g'%v for v in upper))
        prices.append(fees)
    idx=np.array(prices)
    return idx[u.types,u.powers//2-1].T
if __name__=='__main__':
    a=table(np.load(base/'leg.npz')['top'],True)
    print('union',49*30*np.exp(-16))

