"""Signed exposure, retarded insertion and constrained gauge on common Wick slots."""
from lift import *
import importlib.util
from seven import split
from pressure import S,canonical
import support,math,gc
def module(key,filename):
    spec=importlib.util.spec_from_file_location(key,here.parent/filename)
    obj=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj
ret=module('response_return','return2/check.py')
exposure=module('response_exposure','twice/exposure.py')

def new():return defaultdict(lambda:defaultdict(lambda:[0,0]))
def put(out,w,v,a,b):
    x=out[w][v]
    x[0]+=a
    x[1]+=b

def gauge(upper,n):
    bound=new()
    # Assemble delta0 J first. The sign of the sought term is negative.
    for d in (5,6):
        l=n-d+1
        if not (2<=l<=3):continue
        for (i,j,r,M),c in upper[d].items():
            for t,a,b in ((r,i,j),(i,j,r),(j,r,i)):
                for u,v,sign in ((a,b,-1),(b,a,1)):
                    tag=tuple(sorted(M+(t,v)))
                    lo,hi=mul(c,sign*q[t]*S)
                    put(bound,(tag,v),u,floor(lo),ceil(hi))
    raw=new()
    for (tag,v),row in bound.items():
        order=n-len(tag)
        need=max(0,n-6-tag.count(61))
        for u,(lo,hi) in row.items():
            if not (lo or hi):continue
            if need>order:continue
            if need==order:
                if u!=61:continue
                vals=[((61,)*order,F(-1,6) if order==3 else F('-.412'))]
            else:vals=split(order,u,need)
            for word,z in vals:
                w=tuple(sorted(tag+word))
                a,b=(lo,hi) if z>0 else (hi,lo)
                put(raw,w,v,a*z.numerator//z.denominator,-((-b*z.numerator)//z.denominator))
    return raw

def reduce(raw,meta):
    out=new()
    for w,values in raw.items():
        rep,match=canonical(w)
        if rep not in meta:
            assert support.reach(rep),(w,rep)
            m=Counter(rep)
            denom=sum(q[i] for i in rep)
            mult=F((48//len(match))*prod(factorial(n) for n in m.values()),(48*S)**2)
            scale=mult/denom/prod(q[k] for k in rep)
            meta[rep]=[(i,j,m[i],m[j],scale*q[i]*q[j]/(m[i]*m[j])) for i,j in combinations(sorted(m),2)]
        for A in match:
            for u,(a,b) in values.items():put(out,rep,A[u],a,b)
    return out

def price(meta,*args):
    l=h=0
    for w,groups in meta.items():
        slot=defaultdict(lambda:[0,0])
        for d in args:
            if w not in d:continue
            for u,(a,b) in d[w].items():
                z=slot[u]
                z[0]+=a
                z[1]+=b
        for i,j,ni,nj,f in groups:
            a=nj*slot[i][0]-ni*slot[j][1]
            b=nj*slot[i][1]-ni*slot[j][0]
            if not a and not b:continue
            l+=max(0,a,-b)**2*f.numerator*10**48//f.denominator
            h+=-((-max(abs(a),abs(b))**2*f.numerator*10**48)//f.denominator)
    return [fmt(F(math.isqrt(l),10**24)),fmt(F(1+math.isqrt(h),10**24),-1)]
def test(n,upper):
    meta={}
    print('Exposure',n,file=sys.stderr,flush=True)
    E=reduce(exposure.raw_terms(n,n-6),meta)
    raw=new()
    for (w,i),(a,b) in ret.raw_terms(n,n-6).items():put(raw,w,i,floor(S*a),ceil(S*b))
    R=reduce(raw,meta)
    del raw
    print('Gauge',n,file=sys.stderr,flush=True)
    G=reduce(gauge(upper,n),meta)
    print('Orbits',len(meta),file=sys.stderr,flush=True)
    return dict(orbit_count=len(meta),E=price(meta,E),return_term=price(meta,R),
              negative_gauge=price(meta,G),ungauged=price(meta,E,R),
              joint=price(meta,E,R,G))
if __name__=='__main__':
    val,upper,lower=runlift(path=here/'fit.json.gz' if '--fit' in sys.argv else PATH)
    print('Recovered static part',val['before_dynamic_lower'],file=sys.stderr,flush=True)
    out=dict(law='gamma only, exactly two insertions, modulo gradients',blocks={})
    if '--fit' in sys.argv:out['static']=val
    for n in (8,7):
        out['blocks'][n]=test(n,upper)
        print(out['blocks'][n],file=sys.stderr,flush=True)
        gc.collect()
    print(json.dumps(out,indent=1))
