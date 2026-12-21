"""Signed T4 preparation correction: positive affine tangent, deterministic verification.
All squared fees scaled by 1e6; input beta is physical RMS. No draws or fits to the tests.
"""
from pathlib import Path
from mpmath import iv
import json,sys,functools
from fractions import Fraction as F
iv.dps=45
R=iv.mpf
here=Path(__file__).resolve().parent
src=here.parents[1]/'goal03r4_next/a_lower/cone/force.tsv'
tail={int(k): (R(p)/10**60,R(e)/10**60) for k,p,e in (row.split() for row in src.read_text().splitlines()[1:])}
def upper(x):
    v=int(float(x.b)*1.e12)+1
    while not R(v)/10**12>x:v+=1
    return str(v)+'e-12'
def cosh(x):return (iv.exp(x)+iv.exp(-x))/2
def sinh(x):return (iv.exp(x)-iv.exp(-x))/2
C=cosh(R('.30'))/(2*(1-iv.exp(-R('1.37'))))
K=(iv.exp(R('.30'))-iv.exp(-R('1.37')))/(1-iv.exp(-R('1.37')))
alpha=iv.sqrt(R('8.548457'))
@functools.lru_cache(None)
def fee(k):
    assert 20<=k<=55
    if k==55:return R(0)
    c=iv.sqrt(R(k)/100)
    v=w=old=R(0)
    for i in range(k,55):
        p,ex=tail[i]
        d=(iv.sqrt(R(i+1)/100)-c)**2-(iv.sqrt(R(i)/100)-c)**2
        assert d>old
        v+=p*d
        w+=ex*100*(d-old)
        old=d
    return iv.sqrt(min(v.b,w.b)/(64*iv.pi))
def design(z):
    import design as D
    beta=z/10
    cap=D.optimize(beta)
    val,r,a,v,_=D.charge(cap,beta)
    _,y,q=D.cost(r,cap,beta=beta,change=True)
    m=D.np.sqrt((D.Q[cap[:48]-20]@y[:-1,:,None]).squeeze())/r
    rd=lambda t: int(round(t*10**8))
    return dict(beta=z,cap=cap.tolist(),u=rd(y[48,0]**.5),q=rd(q),
                h=[rd(t**.5) for t in y.sum(axis=1)],m=[[rd(p),rd(q)]for p,q in m])
def verify(data):
    cap=data['cap']
    beta=R(data['beta'])/10
    u=R(data['u'])/10**8
    q=R(data['q'])/10**8
    h=[R(n)/10**8 for n in data['h']]
    assert len(cap)==64 and len(h)==49 and len(data['m'])==48
    assert all(type(c)==int and 20<=c<=55 for c in cap)
    assert beta>0 and u>0 and q>0 and min(h[1:])>0 and h[0]==0
    b=sum(R(k)/3200 for k in cap[48:])
    d=(cosh(b)-1,sinh(b))
    tv=1000*K*sum(fee(cap[i])*iv.exp(R(sum(cap[48:i]))/6400)for i in range(48,64))
    c0=C*(alpha**2+alpha*u)+tv*h[48]/2
    c2=C*(1+q/beta)
    w=[C*((1+alpha/u if j==0 else R(0))+(1+beta/q)*d[j])+tv/(2*h[48])for j in range(2)]
    p=[R(0),R(0)]
    for j in range(47,-1,-1):
        m=[R(t)/10**8 for t in data['m'][j]]
        assert len(m)==2 and (min(m)>0 if j else (m[0]==0 and m[1]==0))
        for i in range(2):
            p[i]=max(p[i].b,(w[i]*(1+m[i])).b)
        if j:
            g=[w[i]*(1+1/m[i]) for i in range(2)]
            a=R(cap[j])/3200
            v=K*1000*fee(cap[j])
            w=[g[i]*cosh(a)+g[1-i]*sinh(a)+v/(2*h[j])for i in range(2)]
            c0+=v*h[j]/2
    # Simultaneous original preparation energies, no separate per-step assumptions.
    c0+=p[0]*R('.697628544')+p[1]*R('3.141107333')
    return dict(constant_micro=upper(c0),beta_squared=upper(c2),
                test_22_5_micro=upper(c0+c2*R('22.5')**2))
def receipt(deck):
    costs=[verify(row)for row in deck]
    old=C*(R('288.270472')+R('3.584239756')*alpha**2+R('1.199707190')*R('22.5')**2)+K*R('8.609443')
    assert old>661 and min(F(a['test_22_5_micro'])for a in costs)<636
    return dict(sealed=False,law='MH .001 signed correction only',old_test_22_5_micro=upper(old),
                step_tv={str(k):upper(fee(k)*10**6)for k in range(20,56)},rows=costs,
                omitted='T_V, direct gate switch, inherited bad region and both label and support transfers')
def corrected(beta2):
    d=json.loads((here/'prices.json').read_bytes())
    assert d==receipt(json.loads((here/'deck.json').read_bytes()))
    return min(F(z['constant_micro'])/10**6+F(z['beta_squared'])*F(beta2)for z in d['rows'])
if __name__=='__main__':
    assert __debug__
    def save(name,d):
        with (here/name).open('xb') as f:f.write((json.dumps(d,indent=1)+'\n').encode())
    if '--design' in sys.argv:
        deck=[design(z) for z in (200,215,225,235)]
        save('deck.json',deck)
        save('prices.json',receipt(deck))
    else:
        out=receipt(json.loads((here/'deck.json').read_bytes()))
        assert out==json.loads((here/'prices.json').read_bytes())
        print(out['rows'])
