"""Independent lower certificate from selected complete incoming columns."""
from nine import *
from itertools import combinations
from fractions import Fraction as F
from functools import cache
from independent import action
@cache
def images(t):
    g=action(t)
    return min(g),len(g)
def pick(work):
    q=[]
    for H,v in select(work,8):
        d=H.count(Z);j=2 if d==1 else 1
        H=bytes(sorted(H+bytes([Z])*j))
        k=[int(Qk[i]) for i in H]
        amp=v*v*prod(factorial(r)for r in Counter(H).values())/(images(H)[1]*prod(k)*sum(k))
        q.append((amp,H))
    q.sort(reverse=True)
    return [h for v,h in q if len(h)==9][:640]+[h for v,h in q if len(h)==10][:1800]
def inward(H,trial8):
    out=Counter()
    # Keep this target directed, then recover its full group-summed coefficient.
    for r in ([3,2]if len(H)==9 else [3]):
        for U in sorted(set(combinations(H,r))):
            p=plus(*(modes[i]for i in U))
            if p not in num:continue
            R=list(H)
            for i in U:R.remove(i)
            k=num[p];R.append(k)
            u=bytes(sorted(R))
            if len(u)==8 and not trial8 and u.count(Z)>2:continue
            word,o=images(u)
            f=F(-1,6)if r==3 else (-F('.412')-F('.18')*sum(a*b for a,b in zip(modes[U[0]],modes[U[1]])))
            order=factorial(r)//prod(factorial(s)for s in Counter(U).values())
            out[word]+=F(images(H)[1]*order*u.count(k),o)*f
    return out
def apply(chosen,source,trial8=False):
    output=Counter();count=0
    rows=Counter()
    for H in chosen:
        lo=hi=F()
        for t,x in inward(H,trial8).items():
            if t not in source:continue
            a,b=source[t]
            lo+=x*(a if x>=0 else b)
            hi+=x*(b if x>=0 else a)
            count+=1
        k=[int(Qk[i])for i in H]
        b=prod(factorial(n)for n in Counter(H).values())*500**(len(H)+1)
        d=10**36*prod(k)*sum(k)*images(H)[1]
        output[len(H)]+=max(0,lo,-hi)**2*b*10**48//d
        rows[len(H)]+=1
    return dict(nonzero_links=count,rows={str(k):v for k,v in rows.items()},
             lower={str(k):fmt(isqrt(v))for k,v in output.items()})
def data(work,chosen,extra=None):
    ys=set()
    for H in chosen:ys.update(inward(H,extra is not None))
    old={}
    for t,a in select(work,8):
        if t in ys:old[t]=(a,a+2)
    for t,a,b in all7(work):
        if t in ys:old[t]=(a,b)
    if extra:
        # Input must be sorted mode bytes then signed int128, coefficient in
        # 1e-18 micro-units, before division by the OU rate. Check all records.
        n=0
        with extra.open('rb')as f:
            while raw:=f.read(24*8192):
                for t,v in struct.iter_unpack('<8s16s',raw):
                    n+=1
                    if t in ys:
                        y=int.from_bytes(v,'little',signed=True)*500
                        q=sum(int(Qk[i])for i in t)
                        a,b=old.get(t,(0,0))
                        old[t]=a+y//q,b-(-y//q)
        assert n==31142228
    return old
def run(work):
    chosen=pick(work)
    images.cache_clear()
    a=data(work,chosen)
    return apply(chosen,a)
if __name__=='__main__':
    work=Path(sys.argv[1])
    d=run(work)
    print(d)
    dump(d,'reverse.json')
