"""Order statistics for enlarged sets, cap and infinite excess. No simulation."""
import numpy as np
from pathlib import Path
from mpmath import iv
from math import comb
iv.dps=42
R=iv.mpf
home=Path(__file__).resolve().parent
n=180224
ks=[0,3,8,20,64]
qs=[R(i)/1000 for i in [3795,3677,3575,3440,3215]]
def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def tail(x,j=24):
    y=R(0)
    for i in range(j,0,-1):y=i/(x+y)
    return phi(x)/(x+y)
def risks():
    for k,q in zip(ks,qs):
        p=tail(q,25)
        r=sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(k+1))
        print('rank, q, log failure ceiling',k+1,float(q.b),float(iv.log(r).b))
        assert r<iv.exp(-13)
    u=iv.exp(-9.5)+245*iv.exp(-13)
    print('risk ceiling',float(u.b))
    assert u<R('.00063')
def total(cap,v,verbose=True):
    assert cap.shape==(n,) and np.all((cap>=0)&(cap<=2))
    assert v.shape==(49,5) and np.isfinite(v).all() and (v>0).all()
    # exact summation of upward-rounded binary64 samples on dyadic grid
    a=np.ceil(cap*2**36).astype(np.int64)
    b=R(int(a.sum()))/(n*2**36)
    c=R(sum(int(x)**2 for x in a))/(n*2**72)
    mean=b+c+R('23.75')/n
    print('cap mean, square, confidence, total',*(float(x.b) for x in (b,c,R('23.75')/n,mean)))
    items=[]
    for j,row in enumerate(v[:-1],1):
        for z,q,k in zip(row,qs,ks):
            items.append((float(z),tail(q+R(j)/8),j,k))
    q=qs[0]
    x0=float(v[-1,0])
    items.append((x0,tail(q+6),49,0))
    x=2.
    p=mean/2
    y=R(0)
    rows=[]
    for z,r,j,k in sorted(items,key=lambda t:t[0]):
        if z>x0:break
        if z>x:
            dy=(R(z)-R(x))*p
            y+=dy
            rows.append((x,z,float(p.b),float(dy.b),j,k))
            x=z
        if r.b<p.b:p=r.b
    if verbose:
        print('largest finite layers (left,right,p,cost,right j,k)')
        for row in sorted(rows,key=lambda t:-t[3])[:7]:print(*row)
    assert x==x0 and x0>=2
    z=q+6
    far=16*R(x0)/6*phi(z)/(z*(z-R('2.5')))
    loss=mean+y+far
    gain=R('.0029781580234566')-loss
    print('finite excess, far, loss, gain',float(y.b),float(far.b),float(loss.b),float(gain.a))
    return gain

def read(name):
    risks()
    data=np.load(home/name)
    a=total(data['cap'],data['rank'])
    l=R('.0002805')*(1 if name in ('main.npz','strong.npz') else R('.25'))
    b=a-l
    print(name,'net J minus dynamic fees at respective spacing',float(b.a))
    return b
if __name__=='__main__':
    risks()
    for name in ['partial.npz','main.npz','strong.npz']:
        if (home/name).exists():read(name)
