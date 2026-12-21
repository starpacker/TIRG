"""Exact rank 7/8 source. Two uncontracted force vertices on four labelled roots."""
from pathlib import Path
import sys,gzip
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_fifth'))
from rank import qk,s,c,F,Counter,defaultdict,cache,json,install
from math import prod
assert __debug__ and c.SCALE==10**55
ext=bytes(qk.id0[k] for k in s.legs)
q=tuple(F(qk.q[k],500) for k in range(123))
W=s.groups_cache()
total=sum(q[k] for k in ext)
@cache
def initial():
    return sum(w*s.fil(R,T) for (R,T),w in s.base(W).items())*F(1,total)
@cache
def kernels(i,other,x,y):
    # x,y are increments in total OU rate at the first and second insertions.
    # A child of i always belongs to the same exposure class as i.
    C=initial()
    U=c.I(F())
    for p,w in W.items():
        a=p[i]
        b=p[other] if other>=0 else a
        l=sum(q[k] for k,n in zip(ext,p) if n>0)
        r=sum(q[k] for k,n in zip(ext,p) if n==2)
        if a>0:
            C+=s.fil((l,l+x),(r,))*w
            if b>0:U+=s.fil((l,l+x,l+x+y),(r,))*w
        if a==2:
            C+=s.fil((l+x,),(r,r+x))*w
            if b>0:U+=s.fil((l+x,l+x+y),(r,r+x))*w
            if b==2:U+=s.fil((l+x+y,),(r,r+x,r+x+y))*w
    return U+C*F(1,total+x)
@cache
def power(n,x):
    assert n in (2,3)
    return -F(1,6) if n==3 else (x-s.m)/100-s.beta/2
@cache
def suffix(target,r):
    rows=defaultdict(list)
    for H,v in qk.replacement(target,r):rows[qk.rate(H)].append((H,v))
    return dict(rows)
@cache
def all_rates(target,r):
    return tuple(sorted(suffix(target,r)))
def terms(N):
    assert N in (7,8)
    install()
    out=Counter()
    for k in range(2,4):
        l=N-2-k
        if l not in (2,3):continue
        for i,root in enumerate(ext):
            other=ext[:i]+ext[i+1:]
            for R,v in qk.replacement(qk.w[root],k):
                x=F(qk.rate(R),500)-q[root]
                w=power(k,x)*v
                after=other+R
                for j,b in enumerate(ext):
                    if i==j:continue
                    B=qk.canon(after.replace(bytes([b]),b'',1))
                    for t in all_rates(qk.w[b],l):
                        y=F(t,500)-q[b]
                        out[B,t]+=kernels(i,j,x,y)*(w*power(l,y))
                for b,n in Counter(R).items():
                    B=qk.canon(after.replace(bytes([b]),b'',1))
                    for t in all_rates(qk.w[b],l):
                        y=F(t,500)-q[b]
                        out[B,t]+=kernels(i,-1,x,y)*(w*n*power(l,y))
    return out
def filename(N):return here/('terms'+str(N)+'.json.gz')
def load_terms(N):
    with gzip.open(filename(N),'rt',encoding='ascii') as fp:
        data=json.load(fp)
    return [(bytes.fromhex(h),t,a,b) for h,t,a,b in data]
def verify(N,write=False):
    p=terms(N)
    tab=[(H,t,v.a,v.b) for (H,t),v in sorted(p.items())]
    size=qk.read('density_six/high_budget')[str(N)]['total_rates']
    assert len(tab)==size
    if write:
        with filename(N).open('xb') as stream:
            with gzip.GzipFile(filename='',mode='wb',fileobj=stream,mtime=0) as fp:
                fp.write(json.dumps([(h.hex(),t,a,b) for h,t,a,b in tab],separators=(',',':')).encode('ascii'))
    assert load_terms(N)==tab
    return dict(degree=N,slots=len(tab),template_words=len(set(k for k,_,_,_ in tab)),
                max_radius_units=max(b-a for _,_,a,b in tab),scale=c.SCALE)
if __name__=='__main__':
    print(json.dumps([verify(n,'--write' in sys.argv) for n in [7,8]],indent=1))
