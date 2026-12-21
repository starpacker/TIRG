"""Numerical cross-check of the reverse generator kernels. No import from six/kernel.py.
All arithmetic uses decimal numbers, not interval certificates. Endpoint marginals
are computed by solving first-order ODEs. Time unit is a frame."""
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path
import json

getcontext().prec=78
ROOT=Path(__file__).resolve().parents[1]
N=39
h=D('0.004')
q={slot:D(rate) for slot,rate in zip('acd',('11.974','47.974','20.974'))}
assert __debug__


def scalar(x):
    z=Fraction(x)
    return D(z.numerator)/D(z.denominator)


def zero():
    return [D(0)]*(N+1)


def accumulate(dst,src,k):
    for i,x in enumerate(src):
        dst[i]+=k*x


def series(data,r):
    # Polynomial in s=x-j of exp(-r*s) c(x), including all input coefficients.
    z=zero()
    for a,b,w in data:
        rho=D(b)/250000-r
        t=scalar(w)*(-D(a+b)/250000).exp()
        for i in range(N+1):
            z[i]+=t
            t=t*rho/(i+1)
    return z


def at(p,s):
    acc=p[-1]
    for x in reversed(p[:-1]):
        acc=x+s*acc
    return acc


def roots(p):
    # Numerical Rolle isolation. A tiny multiple root cannot change our displayed variation.
    if len(p)<=1 or abs(p[0])>sum(map(abs,p[1:])):
        return []
    a=D(0)
    fa=p[0]
    result=[]
    for b in roots([i*x for i,x in enumerate(p) if i])+[D(1)]:
        fb=at(p,b)
        if fa*fb<0:
            l,r=a,b
            for i in range(116):
                m=(l+r)/2
                if at(p,m)*fa>0:l=m
                else:r=m
            result.append((l+r)/2)
        if b<1 and fb==0:result.append(b)
        a,fa=b,fb
    return result


def primitive(p):
    return [D(0)]+[x/i for i,x in enumerate(p,1)]


def integrate(p):
    return sum(x/i for i,x in enumerate(p,1))


def measure(p):
    f=primitive(p)
    a=[at(f,s) for s in [D(0)]+roots(p)+[D(1)]]
    return a[-1],sum(abs(x-y) for x,y in zip(a,a[1:]))


def combine(rows):
    return tuple(map(sum,zip(*rows)))


def ode(p,R,f,start):
    # K'(s)=R K(s)+f p(s)
    k=[start]
    for j in range(N):
        k.append((R*k[-1]+f*p[j])/(j+1))
    return k


def build(ref):
    before=defaultdict(zero)
    after=defaultdict(zero)
    static=raw=D(0)
    for row in ref:
        j=row['cell']
        history=list(zip('acdd',row['history']))
        C=series(row['exponents'],D(0))
        raw+=integrate(C)
        # Split the y integral at each read time. All surviving older reads
        # propagate jointly up to y with scalar transport factor D0 exp(-R*(y-l)).
        for l in range(j+1):
            old=[(s,t) for s,t in history if 0<=t<=l]
            R=h*sum(q[s] for s,t in old)
            D0=(-h*sum(q[s]*(l-t) for s,t in old)).exp()
            RT=(-R).exp()
            damped=series(row['exponents'],R)
            k=j-l
            if k==0:
                static+=D0*integrate(damped)
            for idx,(slot,t) in enumerate(history):
                if not 0<=t<=l:continue
                rem=tuple(sorted(('acd'.index(a),-1 if v==-1 else max(0,v-l))
                                 for e,(a,v) in enumerate(history) if e!=idx))
                split=before[slot,rem,j,l]
                factor=h*D0
                if k==0:
                    accumulate(split,C,factor/R)
                    accumulate(split,damped,-factor/R)
                else:
                    accumulate(split,C,factor*(1-RT)/R)
                if any(b>0 for a,b in rem):
                    assert k>0
                    accumulate(after[slot,rem,k,'intermediate'],C,factor*(1-RT)/R)
                else:
                    # For a positive fractional lag s, integrate the two moving
                    # boundaries in opposite directions using their ODEs.
                    lag=ode(C,R,-factor,factor*integrate(damped))
                    assert abs(sum(lag))<D('1e-46')
                    accumulate(after[slot,rem,k,'endpoints'],lag,D(1))
                    if k:
                        prior=ode(C,R,factor*RT,D(0))
                        assert abs(sum(prior)-lag[0])<D('1e-46')
                        accumulate(after[slot,rem,k-1,'endpoints'],prior,D(1))
    return raw,static,before,after


def test_pair(m,row):
    for name,x in zip(('signed','variation'),m):
        l,r=map(D,row[name])
        assert l<=x<=r,(name,x,l,r)


def record(m):
    return {name:format(x,'.34f') for name,x in zip(('signed','variation'),m)}


def run():
    data=json.loads((ROOT/'six_review/cuts.json').read_bytes())['groups']
    raw,static,before,after=build(data)
    # First use generator and stationarity identities, then inspect target.
    def summarize(dictionary):
        return {s:combine(measure(p) for k,p in dictionary.items() if k[0]==s) for s in q}
    lo=summarize(before)
    hi=summarize(after)
    mismatch={s:abs(hi[s][0]-lo[s][0]) for s in q}
    assert max(mismatch.values())<D('1e-46')
    balance=abs(raw-static-sum(q[s]*hi[s][0] for s in q))
    assert balance<D('1e-46')
    target=json.loads((ROOT/'six/kernel.json').read_bytes())
    assert D(target['stationary_coefficient'][0])<=static<=D(target['stationary_coefficient'][1])
    assert D(target['grouped']['signed'][0])<=raw<=D(target['grouped']['signed'][1])
    for s in q:
        test_pair(lo[s],target['derivative'][s]['before'])
        test_pair(hi[s],target['derivative'][s]['after'])
    test_pair(combine(hi.values()),target['derivative_total'])
    checked=set()
    for row in target['details']:
        key=row['slot'],tuple(map(tuple,row['rem'])),row['cell'],row['kind']
        assert key in after and key not in checked
        test_pair(measure(after[key]),row)
        checked.add(key)
    assert checked==set(after)
    return dict(scope='Independent decimal cross-check, not an enclosure',
                order=N,prec=getcontext().prec,groups_checked=len(checked),
                prior_groups=len(before),static=format(static,'.34f'),raw=format(raw,'.34f'),
                before={s:record(lo[s]) for s in q},after={s:record(hi[s]) for s in q},
                total=record(combine(hi.values())),
                balance_error_lt='1e-46',signed_merge_error_lt='1e-46',
                all_inside_kernel_json=True)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
