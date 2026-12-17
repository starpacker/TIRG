"""Convex action costs at the genuine pre-step calendar times."""
from drift import *
from scipy.special import ndtr

def lower_tail(z):
    if z>=18*step:return R(0)
    return cdf(max(-18*step,z))

def lognormal(t,logk):
    # E(W_t-k)_+^2 for a deterministic action.
    w=sqrt(2*t)
    k=iv.exp(logk)
    a=iv.exp(2*t)*tail(-grid_up((3*t-logk)/w))
    b=2*k*lower_tail(grid_up((logk-t)/w))
    d=k*k*tail(-grid_up((-logk-t)/w))
    return (a-b+d).b

@lru_cache(None)
def row(age,x,y,u,v,z):
    c=R(age)/64
    t=c*rr(y)
    w=sqrt(2*t)
    p=cdf(z)
    h=iv.exp(2*w*R(z)/step-2*t)
    gap=iv.exp(2*t)*tail(z-grid_up(2*w))-h*p
    assert z>0 and h>1 and gap>0
    gain=2*c*rr(y-x)*gap+c*h*rr(u-v)
    return gain,h

@lru_cache(None)
def tails(stop,age):
    assert 48<=age<=64 and 35<=stop<=224
    cap=F(stop,100)
    ratio=F(age,64)
    prev=R(0)
    touched=[]
    for x,y,u,v,z in grid:
        if x*ratio>=cap:break
        if y*ratio>cap:
            last=cap/ratio
            v=u+(v-u)*(last-x)/(y-x)
            y=last
        gain,h=row(age,x,y,u,v,z)
        assert h>=prev
        touched.append((rr(x*ratio),gain))
        prev=h
        if y*ratio==cap:break
    assert y*ratio==cap
    pending=h*rr(v*ratio)
    rows=[(rr(cap),R(0))]
    for t,gain in reversed(touched):
        pending+=gain
        rows.append((t,pending))
    return rows

@lru_cache(None)
def optimized(stop,age):
    curve=tails(stop,age)
    t=np.array([float(a.mid) for a,b in curve])
    tail_cost=np.array([float(b.b) for a,b in curve])
    w=np.sqrt(2*t)
    z=[]
    for j in range(140):
        logk=R(j)/10
        k=iv.exp(logk)
        a=float(logk.mid)
        b=float(k.mid)
        pre=np.exp(2*t)*ndtr((3*t-a)/w)-2*b*ndtr((t-a)/w)+b*b*ndtr((-a-t)/w)
        r=int(np.argmin(pre+tail_cost))
        t0,v=curve[r]
        upper=lognormal(t0,logk)+v
        assert upper>0
        z.append((k,sqrt(upper)))
    return z

if __name__=='__main__':
    for age in (48,56,64):
        v=optimized(80,age)
        print('prefix, F for log k = 0,1,2,3,4,5,6',age,*[float((r*r).b) for k,r in v[:70:10]],flush=True)

