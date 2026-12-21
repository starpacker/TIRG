"""Uniform white symmetric cubic operator bound via redistribution of the odd leg."""
from jet import *
from collections import Counter
from math import ceil
import json
def words(arm):
    cam=set(list(space.angles())[arm][0])
    for t in sorted(cam):
        for i in range(123):
            p=sub(w[t],w[i])
            for j in range(123):
                h=idx.get(sub(p,w[j]))
                if h is None or (i in cam and j in cam and h in cam):continue
                yield t,i,j,h
def optimize(arm):
    hs=list(words(arm))
    t,i,j,l=np.asarray(hs).T
    a=np.asarray(w)
    bins=np.stack((a[t]-a[i],a[t]-a[j],a[t]-a[l]))
    h=((bins[:,:,0]+6)*13+bins[:,:,1]+6)*13+bins[:,:,2]+6
    z=np.array(q,float)
    c=1/(36*z[i]*z[j]*z[l])
    n=13**3
    r=np.ones(n)
    def chart(r):return np.bincount(h[0],c*(3*r[h[0]]/np.sum(r[h],axis=0))**2,minlength=n)
    init=chart(r)
    for k in range(120):
        f=chart(r)
        r=np.clip(r*(f.max()/np.maximum(1e-25,f))**.55,1,1000000)
    # Integer priorities make exact verification cheap.
    r=np.floor(64*r).astype(int)
    print('start, fit',np.sqrt(init.max()),np.sqrt(chart(r).max()),flush=True)
    return {str(k):int(r[k])for k in range(n) if init[k]>0}
def verify(arm,priorities):
    def addr(t,i):
        x,y,z=map(int,sub(w[t],w[i]))
        return ((x+6)*13+y+6)*13+z+6
    masses=Counter()
    n=10**28
    for t,i,j,l in words(arm):
        s=[addr(t,a)for a in (i,j,l)]
        r=[priorities[str(h)] for h in s]
        entry=F(3*r[0],sum(r))**2/(36*q[i]*q[j]*q[l])
        masses[s[0]]+=ceil(n*entry)
    assert len(masses)==len(priorities) and min(priorities.values())>0
    cap=F('.024998')if arm==0 else F('.025305')
    assert max(masses.values())<cap**2*n
    return dict(bins=len(masses),scaled=max(masses.values()),scale=n,cap=str(cap))
if __name__=='__main__':
    assert __debug__
    f=here/'cubic.json'
    if '--store' in sys.argv:
        v=[optimize(a)for a in [0,1]]
        with f.open('x')as fp:json.dump(v,fp,separators=(',',':'));fp.write('\n')
    for arm,r in enumerate(json.loads(f.read_bytes())):
        print('AB'[arm],verify(arm,r),flush=True)
