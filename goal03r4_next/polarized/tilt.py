"""One Gaussian normalization with two shifts. Interval reduction by cells."""
from moment import *
import functools
@functools.lru_cache(None)
def lag(arm,la,b):return support(R(45)/14 if arm=='A' else R(5)/2,R(24*la),R(b),240)
def quote(arm,r,lam,b,s,steps=4):
    U=R('.54')-iv.log(R('.62632568'))+17*iv.log(2)
    m=R(0)
    worst=R(0)
    for ll in range(0,lam,steps):
        w=max(R(0),R(ll)-R('2.172')-iv.log(16))
        z=lag(arm,min(ll+steps,lam),b)
        for i,(u,v) in enumerate(zip(grid,grid[1:])):
            if v>r:break
            c=max(w,R(levels[i])/10)
            def term(p):
                h=1+(1+p)*s
                B=48*(iv.log(1+s)*(1+p)-iv.log(h))/p
                # Globally maximize the concave square-root term on [0,v].
                # If the location overlaps v, use the unconstrained maximum.
                if z>4*p*p*s*s*v:
                    penalty=((p+1)*z+4*p*iv.sqrt(z*v)-4*p*p*s*v)/h
                else:
                    penalty=z/s
                return (4*p-2)*v+B+penalty-(1-1/p)*c
            q=min(term(R(p)/10).b for p in (10,11,12,14,16,18,20,23,26,30))
            m+=iv.exp(q)
            if q>worst:worst=q;case=(ll,u)
    return iv.exp(U)*m,case
if __name__=='__main__':
    for arm in 'AB':
        for a in ('.1','.2','.3','.4','.5','.6','.7','.8','1','1.2','1.5'):
            q,case=quote(arm,8,82,18,R(a))
            print(arm,a,float(q.b),case,flush=True)
