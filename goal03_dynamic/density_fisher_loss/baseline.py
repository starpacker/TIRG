"""Visible covariance baseline, Gaussian and density transfer size only."""
from direct import *
from math import comb
from functools import cache
@cache
def wp(a,b):
    x=Counter(a);y=Counter(b)
    shared=tuple(i for i in x if y[122-i])
    out=[]
    for u in product(*(range(1+min(x[i],y[122-i]))for i in shared)):
        h=x+y;z=1.
        for i,t in zip(shared,u):
            h[i]-=t;h[122-i]-=t
            z*=comb(x[i],t)*comb(y[122-i],t)*fac(t)/qN[i]**t
        out.append((tuple(sorted(h.elements())),z))
    return out
def combine(A,B):
    v=Counter()
    for a,x in A.items():
        for b,y in B.items():
            for h,z in wp(a,b):
                v[h]+=x*y*z
    return v
def norm(B):
    return sum(x*x*prod(fac(j)for j in Counter(h).values())/prod(qN[i]for i in h)for h,x in B.items())
def cost(V,a,freeze,s):
    t=Counter()
    for (i,j),v in V.items():
        b=Counter({w:x for w,x in v.items()if 61 not in w or freeze})
        for k,l in ((i,j),(j,i)):
            y=tuple(sorted([k,61]))
            h=tuple(sorted([k,61,61]))
            if freeze:
                z=(0,0,0)
                kk=list(q)[k]
                p=float(defect(kk,s)[tuple(sorted([kk,z]))])
                b.update(combine({y:p,h:-.5},{(l,):a}))
        b.update(combine({(i,):a},{(j,):a}))
        t.update({h:2*x for h,x in combine(b,{tuple(sorted(122-i for i in w)):x for w,x in b.items()}).items()})
    gamma=t[()]
    v=norm(t)-gamma**2
    return [a,gamma,sqrt(v),gamma+.425192*sqrt(v)]
if __name__=='__main__':
    data={}
    with engine()as dll:
        for cam in 'A':
            for s in (1,-1):
                d,r=forward(cam,s,dll)
                vals={}
                for freeze in (True,False):
                    table=[cost(r,a,freeze,s)for a in (0,.25,.45,.6,.75,.9,1.1)]
                    assert abs(table[0][1]-d['keep0'if freeze else'visible'])<1e-10
                    print(s,freeze,table,flush=True)
                    vals['nonzero'if freeze else'all']=table
                data[cam+str(s)]=vals
    if '--store'in sys.argv:
        with (here/'baseline.json').open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
