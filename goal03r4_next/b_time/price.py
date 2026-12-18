"""Pricing the signed one-step reverse integral, with PSD budgets on remaining terms."""
from lags import *
import hashlib
base=Path(__file__).resolve().parent
def receipt():
    hashes=[row.strip().split() for row in (base/'freeze.md').read_text(encoding='utf8').splitlines() if row.endswith('.py')]
    assert len(hashes)==2
    for k,f in hashes:
        assert hashlib.sha256((base/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==k.lower()
    rows=[json.loads(x) for x in (base/'formal.jsonl').read_text(encoding='ascii').splitlines()]
    assert [r['i'] for r in rows]==list(range(128)) and len({r['sha'] for r in rows})==128
    assert all(r['size']==16384 and len(r['sha'])==64 and abs(r['total'])<10*2**43*16384 for r in rows)
    V=sum(r['total'] for r in rows)
    display('formal n,risk,gate,coin,fallback,log sum',2**21,iv.exp(-R('8.2')),min(r['min_gate'] for r in rows),
            sum(r['coins'] for r in rows),sum(r['fallback'] for r in rows),V)
    display('averages, uncalibrated, raw cap, largest G',sum(r['empirical_primary'] for r in rows)/128,
            sum(r['empirical_lag'] for r in rows)/128,max(r['raw'] for r in rows),max(r['gate_bound'] for r in rows))
    u=(R('8.2')-R(V)/2**43)/(R('.18')*2**21)
    us=u+8*R('1.722529e-7')+R('5.273331e-6')
    assert us>0
    value=R('.0026')-us/R('1.2929168')
    display('capped upper, total upper and signed lower before residuals',u,us,value)
    return value.a
def lag_terms(d,radius,clip):
    # Exact same contracts as paired.new, now only for strictly positive lags.
    z=iv.exp(rr(d)/32)
    near=far=R(0)
    for j,r,H,K in old.costs():
        for n in range(48,64,4):
            i=n+r+1
            lag=j-r-1
            if not lag:
                near+=(sq(z)*radius(i-1)+clip)*H
                continue
            pieces=[]
            for c in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                b2,p,e=paired.support(i,c)
                a=R(0)
                for k in J:
                    C,E=old.leg(k,j,r)
                    def weight(x,y):return sq(b2*x[k]**2+p*y[k]**2)
                    a+=C*g02[k]*weight(d2,d4)+E*g2[k]*weight(d02,d04)
                pieces.append((sq(z**lag)*(a/16000+H*(e+radius(i)))).b)
            far+=min(pieces)
    return near.b,far.b
def proof(primary):
    iv.dps=45
    d='.55'
    assert force.probability(d)<F('2e-8')
    data=forms.charge((R(839)/10**9,R(1356)/10**9))
    m,y=compare()
    radius=prior.radius(d,data)
    band,paid=prior.band_price(d,radius)
    same,t=min((prior.proof(d,data,t),t) for t in prior.times)
    z=iv.exp(rr(d)/32)
    sigma=sq(scale)
    tau=sq(sigma)
    # Uniform L2 costs for the same-site and lag-0 clipping.
    cw=R(4)**4/5**5*R('2.559')**5/8**4
    ct=cw*iv.exp(45*rr(d)/64)
    sameclip=cw*sq(R('.002307456')**2+R('.002315679')**2)
    near,far=lag_terms(d,radius,ct)
    display('t, cw, ct, same, sameclip, lag0, lag>0',str(t),cw,ct,sigma*same,sigma*sameclip,sigma*near,sigma*far)
    u0=(z-1)*sum(radius(i)**2 for i in range(48,63))
    sn=sum(radius(i)**2 for i in range(49,64))
    pre=(z**48-1)/(z-1)
    # Epre + t Epost <= B(t), delta48^2 + 2 sqrt(sn Epost) <= pre B(t)+sn/(pre t).
    u1=min((pre*sum(hull(data,t,q) for q in (0,1))+sn/(pre*rr(t))).b for t in prior.times)
    u=min((u0+u1).b,(u0+radius(48)**2+2*sq(sn*sum(data[F(1)]))).b)
    a=sq(u)+ct*sq(R(22)/3)
    b=z*sq(band-paid)
    # v/w <= 2/3 on retained pairs, 0 elsewhere. r^2 weighted lags + (3/2)*s^2 <= m^2.
    assert y**2<R(4)/9*b*b*m**2/(a*a+R(2)/3*b*b)
    joint=a*sq(m*m-R('1.5')*y**2)+b*y
    zero=z*sq(paid*2/3)*old.cross(m)
    mart=tau*sq(R(56))/16*(joint+zero)
    display('band, paid, delta error, near and far factors, joint price, score, total mart',band,paid,sq(u),a,b,
            tau*sq(R(56))/16*joint,tau*sq(R(56))/16*zero,mart)
    norm=(primary-sigma*(same+sameclip+near+far)-mart-R('1.899925e-6')).a
    assert norm>0
    mu=norm/250
    M=R('5.5142135985e-6')
    low=(2*mu**2/M).a
    display('normalized, mu, M, lower, W_R decrease',norm,mu,M,low,2*iv.log(low/R('2.5787746516e-5')))
    prior.rebase.guard()
    return mu,low
if __name__=='__main__':
    assert __debug__
    iv.dps=45
    if sys.argv[1:]==['pilot']:
        print('ILLUSTRATIVE ONLY')
        proof(R('.00251'))
    else:
        assert not sys.argv[1:]
        mu,low=proof(receipt())
        assert mu>R('9.0156193733e-6') and low>R('2.9480683412e-5')
        assert 2*R('9.0156193733e-6')**2/R('5.5142135985e-6')>R('2.9480683412e-5')
        assert 2*iv.log(R('2.9480683412e-5')/R('2.5787746516e-5'))>R('.26767162')
