"""Finite-box cost envelope. Directed analytic calculations, no physical draws."""
import sys
from pathlib import Path
from mpmath import iv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/stacked_clock'))
from intervals import grid,levels
iv.dps=50
R=iv.mpf
def price(t,k):
    v=R(0)
    assert t in grid
    for i in range(1,1+grid.index(t)):
        w=R(levels[i]-levels[i-1])/10
        z=R(grid[i]-grid[i-1])*k**2
        if w<z:break
        v+=(iv.sqrt(w)-iv.sqrt(z))**2
    return v
def second(r):
    return sum(iv.exp(2*q-price(p,2)) for p,q in zip(grid,grid[1:]) if q<=r)
def support(T,c,b,M=800):
    u=iv.sqrt(c)
    v=iv.sqrt(T-1)
    top=R(0)
    for i in range(M):
        a=i*u/M
        d=(i+1)*u/M
        e=min((6*d).b,(d+v*iv.sqrt(c-a*a)).b,iv.sqrt(T*c).b)
        top=max(top,(e*(c-2*b*a+b*b)).b)
    return top/9000
def bound(arm,r,lam,b,m,steps=800):
    # r action ceiling per orientation, lam passive Gibbs event,
    # b reference shift on visible modes, m high cap as power of two
    one=R(1)
    T=R(45)/14 if arm=='A' else R(5)/2
    z=support(T,R(24*lam),R(b),steps)
    # s solves 48 s^2=(1+s)z. round on a grid.
    s=R(int(float((iv.sqrt((z/96)**2+z/48)+z/96).b)*1000)+1)/1000
    G=R('.54')-iv.log(R('.62632568'))+16*iv.log(2)+48*iv.log(1+s)+z/s
    p=iv.exp(R('2.172')-lam)*16
    assert p<iv.exp(-R(r))
    # scalar transfer to exact W prior to orientation-specific removal
    extra=iv.exp(-price(r,1))+iv.exp(-(iv.sqrt(-iv.log(p))-iv.sqrt(R(r)))**2)
    L=iv.exp(G)*second(r)
    eta=R('1.1e-72')+extra+L/(4*2**m)
    print(arm,'clock, lambda, b, s, z, log ratio, W^2, E R^2, dyadic level, lost',
            r,lam,b,*[float(x.b) for x in [s,z,G,second(r)]],iv.nstr(L,10),m,float(eta.b))
    return L,eta
def suite():
    print('r, C1, C2, W2 price')
    for r in grid[1:11]:
        print(r,*[float(z.a) for z in [price(r,1),price(r,2),second(r)]])
    for arm in 'AB':
        for q in [(4,48,14,106),(6,60,16,128),(8,82,18,156),(10,100,20,187),(14,126,23,214)]:
            bound(arm,*q)
if __name__=='__main__':
    assert __debug__
    suite()
