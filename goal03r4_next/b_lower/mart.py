"""Certified reverse contraction using static excess and old moment columns."""
from old import *
from paired import d2,d4
from refusal import gate
from pathlib import Path
def receipt():
    rows=[json.loads(x) for x in (Path(__file__).resolve().parent/'formal.jsonl').read_text(encoding='ascii').splitlines()]
    assert len(rows)==128 and [x['k'] for x in rows]==list(range(128))
    assert all(x['size']==16384 and len(x['sha'])==64 and 0<x['total']<=16384*x['mx'] and 0<=x['positive']<=16384 for x in rows)
    assert len({x['sha'] for x in rows})==128
    N=2**21
    total=sum(x['total'] for x in rows)
    hi=max(x['mx'] for x in rows)
    assert 0<hi<10200000*10**6
    display('blocks, n, positives, max, sum',len(rows),N,sum(x['positive'] for x in rows),hi,total)
    theta=R('.95')/10200000
    risk=iv.exp(-R('7.61'))
    assert risk<R('.0005')
    upper=(R('7.61')/theta+R(total)/(10**6-theta*hi))/N
    m=sq(upper/R('1.2929168'))
    display('U upper, static truncated RMS, risk',upper,m,risk)
    return m
def tail():
    K,p=gate('5.4',250,0)
    assert K<R('.37') and p<R('2.33e-9')
    c=R('57.82')**2
    # (X-a)_+^2 <= X^24 a^-22 * (22/24)^22 * (2/24)^2.
    m=R(1700)
    extra=m*(c*K/m)**12*(R(22)/24)**11/12
    bad=c*p**(R(11)/24)
    display('cap rho, bad set, analytic excess and bad-set RMS',K,p,extra,bad)
    return extra+bad
def upper(excess,verbose=True):
    # All terms are norms, same (j,r)-weighted law as conditioned.py.
    A2=R('.021594'); A4=R('.103204')
    shift=R(206)
    leading=sq(shift*A2**2+A4**2*excess)
    hp=lag=mean=bad=R(0)
    c=R('57.82')**2
    T=excess**(R(10)/11)*c**(R(1)/11)
    for j in range(1,4):
        for r in range(j):
            l=j-r-1
            w=R(3-r)/14
            coef=[old.leg(k,j,r)[0] for k in range(3)]
            H2=sq(sum((x*y)**2 for x,y in zip(coef,d2))/12)
            H4=sq(sum((x*y)**2 for x,y in zip(coef,d4))/12)
            FB=min((H4*R('39.15'))**2,conditioned.joint2(H2,H4,'50'))
            hb=sq(FB/3)/1000
            W=sq(H2**2/500+hb**2)
            M=hb+sq(R('.002')/3)*R('.008767')**R('.25')*H4
            delta=sq(l*W**2+l*(l-1)*W*M)
            lag+=w*(delta+hb)**2
            mean+=w*(l*M+hb)**2
            hp+=w*H2**2
            active=sq(R('.002')*(shift*H2**2+sq(R(5)/3)*H4**2*excess))
            drift=sq((shift*FB+H4**2*c*T)/3)/1000
            bad+=w*(l*active+(l+R('.5'))*drift)**2
    grad=A2**2+lag+2*A2*min(sq(lag).b,sq(mean).b)
    total=sq(grad/500+(2*hp+(leading+sq(bad))**2)/10**6)
    if verbose:
        display('total excess, lag, conditional lag, grad, H, gated leading, extra, m*',excess,sq(lag),sq(mean),sq(grad),sq(hp),leading,sq(bad),total)
    return total.b
if __name__=='__main__':
    assert __debug__
    iv.dps=45
    if sys.argv[1:]==['pilot']:
        for x in (5,7,9,11,13):upper(tail()+x)
    else:upper(receipt()+tail())
