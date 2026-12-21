"""Single-time marked polynomial using the common Stein displacement and angular force."""
from pathlib import Path
import sys
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'force_mode'))
from group import *
sys.path.insert(0,str(here0.parent/'six_j'))
import cubic_cost as cc
K=(9,18,45)
def read(name):return json.loads((here0.parent/name).read_bytes())
contrast=read('orbit_new/prices.json')
force=read('force_mode/checked.json')
@lru_cache(None)
def mixed(k,kind,key,t,n,g):
    y=g.numerator//g.denominator
    e=g-y
    p=gmoment(k,kind,key,t,n,y,0)
    if not e:return p
    return up(p,1-e)*up(gmoment(k,kind,key,t,n,y+1,0),e)
@lru_cache(None)
def spectral(k,kind,key,t,g,v):
    step=2 if key[1] and key[2] else 1
    n=step*ceil(F(1,2)/v/step)
    if n>8:return None
    y=(F(1,2)-(n-step)*v)/step
    return up(mixed(k,kind,key,t,n,g),y)*up(mixed(k,kind,key,t,n-step,g),v-y)
@lru_cache(None)
def coeffs(k,kind,key,t,i,tag,inv):
    if not inv:
        z=intensity(k,kind,key,t,0,0,F())
        return rt(z)/48 if z is not None and i==6 and tag=='121' else None
    g=F(6-i)/inv
    if not key[2]:
        return spectral(k,kind,key,t,g,inv)*cc.sector(tag,inv) if inv>=F(1,16) else None
    opt=[]
    for v in ([inv] if tag=='121' else [inv*u for u in (F(1,4),F(1,2),F(2,3),F(3,4))]):
        if tag!='121' and inv-v<F(1,20):continue
        z=spectral(k,kind,key,t,g,v)
        if z is not None:
            opt.append(z*cc.sector(tag,inv-v))
    return min(opt,default=None)

@lru_cache(None)
def charge(k,kind,key,i,q,tag):
    a,b,op=key
    n=sum(q)
    A=i+a; B=n+b
    m=A+B
    assert m
    vals=[]
    for r in range(2,15,2):
        if r<m:continue
        x=F(m,r)
        h=min(F(B),2*x)
        # theta for the force. h-theta is distributed among the explicit remaining displacement legs.
        ts=[F()] if not b else ([min(F(1),h)] if not n else [max(F(),h-n),min(F(1),h)])
        for t in ts:
            c=coeffs(k,kind,key,t,i,tag,1-x)
            if c is None:continue
            c*=up(energy[r],h/2)*up(radius[r],x-h/2)
            if m>h:
                c*=up(F(A,m-h),F(A,2))*up(F(B-h,m-h),(B-h)/2)
            if n:
                c*=prod(up(F(y,n),F(y,2))*up(F(1,j),(h-t)*y/(2*n))
                   for j,y in zip(K,q) if y)
            else:c*=up(F(1,9),(h-t)/2)
            vals.append((c,r,t))
    assert vals,(k,kind,key,i,q,tag)
    return min(vals)
def estimate(slot,kind):
    k=K[slot];index='adc'[slot]
    groups,fixed=bins(k,kind)
    keys=sorted({(a,b,int(h>0)) for a,b,c,h in [*groups,*fixed]})
    norm=rt(sized[k])
    main=F() if kind=='U' else -F(15)/mass**3/prod((mass+j)**(x-int(j==k)) for x,j in zip((1,2,1),K))
    def fn(j):
        vals=force[str(k)]
        if kind=='D':return F(vals['R'][j])+2*F(vals['U'][j])
        return F(vals[kind][j])
    baseline=min(fn(3)*rt(F(contrast[index+'6']['upper'])),fn(2)*rt(F(contrast[index+'8']['upper'])))
    totals=Counter()
    raw=Counter()
    for key in keys:
        for i in range(7):
            for q,mult,tag in cc.combos(slot):
                n=i+sum(key[:2])+sum(q)
                if not n:continue
                c,r,t=charge(k,kind,key,i,q,tag)
                x=c*norm*mult*comb(6,i)
                totals[n]+=x
                raw[str(key)]+=x
    return dict(gaussian=str(main),separated=out(baseline),new=out(sum(totals.values())),
                orders={str(p):out(x) for p,x in totals.items()},
                sectors={k:out(x) for k,x in raw.items()})
if __name__=='__main__':
    print(json.dumps({k:{kind:estimate(slot,kind) for kind in ['R','U']} for slot,k in enumerate(K)},indent=2))
