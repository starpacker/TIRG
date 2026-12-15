"""Bounds with distance-dependent envelopes."""
import major as m
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
def expand(row,t,b=3,c=6,dom=False):
    g0,g,hm,minusplus,j,k,op,*_=row
    r=row[7:13]
    n=row[13:16]
    a=.05
    f=.0000273
    slope=(hm*2 if hm*2>-minusplus else -minusplus)
    R=np.polynomial.polynomial.polyval(t,r)
    e=np.polynomial.polynomial.polyval(t,n)
    G=g0+slope*t+3*j*t**2+4*k*t**3+5*f*t**4+a*(R-r[0])
    h=hm+3*j*t+6*k*t**2+10*f*t**3
    tri=j+4*k*t+10*f*t*t
    quart=k+.00032*t
    mid=(G,e**2,(op+e-n[0])**2,R,h)
    def p(x,y):return m.coeff(*mid,x,y,a,b,c,.005,tri,quart,f)
    if dom:
        return min(m.upper(p(row[16],0)),m.upper(p(row[17],-.8)))
    # m(t) from dissipation floor, incl unshifted square
    base=.5+.04058*(3-t)
    sur=-.85+(.04-.04058*2.974)*(3-t)
    # for t<=3, 2P0 >= 2(r−(1−2.974r)/9).
    if t<=3:
        base-=.04*(3-t)/9
        sur+=.04*2.974*(3-t)/9
    return m.upper(p(base,sur),A,B)
A=m.BB
B=m.mat(m.length+[45.,90.,200.,500.,1500.,4000.,1.e4,3.e4,1.e5])
if __name__=='__main__':
    data=np.load(root/'warm.npy')
    v=np.array([expand(row,0,dom=True) for row in data])
    print('cap',v.mean(),v.max())
    for t in [0,.1,.25,.5,.75,1.,1.5,2.,2.5,3.]:
        S=np.array([expand(row,t) for row in data])
        print(t,S.mean(),np.quantile(S,[.95,.99,.999,1]))
