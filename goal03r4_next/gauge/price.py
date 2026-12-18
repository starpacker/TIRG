"""Simultaneous four-orientation charge. Refuse partial blocks and wrong legacy tables."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import json,sys,hashlib
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root))
from goal03r4_next.dynamic_review.prefix import bound
iv.dps=55
R=iv.mpf
def rr(q):
    v=F(q)
    return R(v.numerator)/v.denominator
def up(v,n=16):
    a=int((v.b*10**n).b)+1
    assert rr(F(a,10**n))>v
    return F(a,10**n)
def price_record(tag,count,N,r):
    file=here/(tag+'.jsonl')
    rows=[json.loads(s) for s in file.read_text(encoding='utf8').splitlines()]
    assert len(rows)==count and [x['j'] for x in rows]==list(range(count))
    assert len(set(x['sha256'] for x in rows))==count
    assert all(len(bytes.fromhex(x['sha256']))==32 for x in rows)
    total=sum(x['total'] for x in rows)
    charge=F('8.6')-F(total,2**44)
    rate=F('.999')/r if r else F(-3)
    value=charge/rate/N
    assert 0<value<1
    print(tag,'count, total, unnormalized bound, normalized file sha256',N,total,float(value),
          hashlib.sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest())
    if tag=='aligned':
        assert min(x['low'] for x in rows)>1.e-9
        print('N_c clipped rows',sum(x['clipped'] for x in rows))
    # Same event, without the log(1+x)<=x relaxation. Negative rate gives
    # a lower bound. Round out only after forming the interval exponential.
    exact=(1-iv.exp(-rr(charge)/N))/rr(rate)
    out=up(exact,18) if r else -up(-exact,18)
    assert (0<out<value if r else value<out<1)
    print('same-event exact inversion',float(out))
    return out
def storage(verbose=True):
    a,b,P=F('.008'),F('.00175'),F('2.2')
    beta=b*(1-(1-a)**16)/a
    d=F('.000458092')
    e=F('.001370161')
    assert F(4**4,5**5)*F('2.559')**5/9**4<e
    v=[bound(i)[0] for i in range(48,64)]
    t=bound(64)[1]
    assert t<F('4.72e-12')
    initial=P*(1+beta)*(v[0]+d)**2
    local=sum((x+e)**2 for x in v)/60
    gate=F(4)/F('4.6')*(sum(v)/16+e)**2
    # Binary conditional entropy continuity with shared label prior.
    tv=up(rr(t)*(1+iv.log(2/rr(t))),19)
    if verbose:print('initial, evolution, gate, TV entropy',*map(float,(initial,local,gate,tv)))
    return initial+local+gate,tv
def quote():
    s,tv=storage()
    local=price_record('static_exact',512,2**23,233)
    gate=price_record('fullgate',512,2**26,2070)
    credit=price_record('aligned',128,2**17,None)
    assert 0<credit<gate
    numerator=local+gate+F('.00004')-credit
    z=F('.62632568')
    assert numerator>0
    eps=up(iv.exp(-R(15)),18)
    total=numerator/z+eps+s
    k=up(rr(total/12+tv),14)
    budget=F('.000553')
    assert 3*iv.exp(-R('8.6'))<rr(budget)
    print('12 kappa_H, kappa, risk',*map(float,(total,k,budget)))
    return k,budget
if __name__=='__main__':
    assert __debug__
    if sys.argv[1:]==['storage']:storage()
    else:quote()
