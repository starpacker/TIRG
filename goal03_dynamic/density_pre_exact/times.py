"""Certified column weights of the first static endpoint, before last drift."""
from pathlib import Path
import sys,json,tempfile,struct
from fractions import Fraction as F
from hashlib import sha256
from collections import defaultdict
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.density_full_gamma import solve as g
root=Path(tempfile.gettempdir())/'tirg-pre-d3'
src=here.parent/'density_all_pre'
den=72*g.D*g.D
num=10**6*250**2
precision=110
scale=1<<precision
code={1487*n+4500*k:n+8*k for n in range(1,8) for k in range(9*n+1)}
allterms=g.terms()
letters={k:i for i,k in g.labels.items()}

def enc(v):
    return bytes(letters[x] for x in v)

def weights(key,core):
    E,T,M,b=core
    u,v,w=(g.unpack((key>>j)%512)for j in (0,9,18))
    p,q=g.rate(E),g.rate(T)
    assert min(u,v)>0 and bool(w)==bool(b)
    if b==0:late,early=(),(q,u,v,p)
    elif b==1:late,early=(q,u),(v,w,p)
    else:late,early=(q,u,v),(w,p)
    X=Y=0
    for c,s,t,r in allterms[core]:
        x,y=g.simplex(tuple(sorted(early)),s)
        a,d=g.simplex(tuple(sorted(late)),t) if b else g.exponential(r)
        X+=min(c*x*a,c*y*d)
        Y+=max(c*x*a,c*y*d)
    # One unit radius includes all outward rounding.
    low=X*num*scale//den
    high=g.ceildiv(Y*num*scale,den)
    assert 0<=high-low<=2
    return (low+high)//2

def tables(E,patterns):
    raw=(root/g.name(E)/'vals.json').read_bytes()
    data=json.loads(raw)
    out=defaultdict(dict)
    rows=[]
    h=sha256()
    for i,mask,(r1,r2)in data:
        T,P,Q=patterns[i]
        M=P+Q
        b=1 if P else 2 if Q else 0
        core=(E,T,M,b)
        assert core in allterms and not(P and Q) and mask<1<<len(M)
        assert r1%2==r2%2==0
        shift=sum((1-2*((mask>>j)&1))*g.rate([k])for j,k in enumerate(M))
        r=g.rate(T)+r1//2
        s=r+(shift if b==1 else r2//2)
        t=r+r2//2+shift
        key=code[r]+(code[s]<<9)+((code[t]<<18) if b else 0)
        if key not in out[core]:out[core][key]=weights(key,core)
        v=out[core][key]
        rows.append(v)
        h.update(v.to_bytes(20,'little',signed=True))
    assert set(out)=={k for k in allterms if k[0]==E}
    meta=dict(columns=len(data),unique=sum(map(len,out.values())),source=sha256(raw).hexdigest(),
              sha256=h.hexdigest(),max_abs=max(abs(t) for t in rows))
    return out,rows,meta

def catalog():
    sys.path.insert(0,str(src))
    import prepare as p
    for E,patterns in p.groups().items():
        words=[[enc(p.code(t))for t in g]for g in patterns]
        yield enc(p.code(E)),words

def pilot(select=()):
    import numpy as np
    results={}
    catalog0=list(catalog())
    import profile as p
    original=p.groups()
    N=p.f.Nodes(10)
    for E,groups in catalog0:
        z=g.name(E)
        if select and z not in select:continue
        tab,rows,meta=tables(E,groups)
        vals=json.loads((root/z/'vals.json').read_bytes())
        term=tuple(g.X[i]for i in E)
        T0,nu=p.assign(term,original[term],[(i,b,tuple(t))for i,b,t in vals],N)
        end=np.zeros(len(vals))
        for (T,j,early),v in T0.items():
            fac=np.exp(-sum(p.z.q(k)*(j-l+N.u)for k,l in early)/p.z.D)
            end+=(N.w*fac)@v
        delta=max(abs(F(float(a))-F(b,scale)) for a,b in zip(end,rows))
        print(z,len(rows),meta['unique'],meta['max_abs']/scale,float(delta),flush=True)
        assert delta<F('1e-8')
        results[z]=meta
    return results

if __name__=='__main__':pilot(sys.argv[1:])
