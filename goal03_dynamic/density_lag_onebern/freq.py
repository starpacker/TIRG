"""Continuous dilation on the same *undiscounted* segmented interpolant as the Bernstein controls."""
from pricing import *
import timed
def delta(s):
    return .004*(40.497-(1-.68261479)*(2.974+9*(1 if s=='a'else 2)))
def exact(s,omega):
    return transform(np.asarray(omega)-1j*delta(s))
def multiplier(W,s,cut):
    v=float(np.linalg.eigvalsh(W).min())
    inv=np.linalg.inv(W)
    h=.004;top=144
    count=round(top/h)+1
    mx=0.
    for j in range(0,count,2400):
        u=exact(s,np.arange(j,min(count,j+2400))*h)[:,cut:]
        mx=max(mx,float(((u@inv)*u.conj()).sum(axis=1).real.max()))
    q=weights[cut:]*np.exp(2*delta(s)*(np.arange(cut//10+1,4)).repeat(10))
    gap=9*sum(q)*h*h/(8*v)
    series=sum((2*n+1)*(sum(factorial(n+r)/(factorial(n-r)*factorial(r)*top**r)for r in range(n+1)))**2 for n in range(10))
    tail=(2/top)**2*(3-cut//10)*series*max(q)/v
    return dict(minimum=v,mesh=mx,error=gap,tail=tail,factor=max(mx+gap,tail))
def verify(s):
    g,w0=np.polynomial.legendre.leggauss(64)
    g=(g+1)*.5;w0*=.5
    leg=np.polynomial.legendre.legvander(2*g-1,9)
    B=leg@lag.f.Nodes(10).inv
    k=np.array([0.,.25,2.7,19.,71.,141.2])
    old=np.hstack([(np.exp((1j*k+delta(s))[:,None]*(j+g))*w0)@B for j in range(3)])
    np.testing.assert_allclose(old,exact(s,k),atol=2e-13,rtol=1e-10)
    return float(np.max(abs(old-exact(s,k))))
def source(s,cut):
    Y=json.loads((hereb.parent/'density_lag_oneouter/timecuts.json').read_bytes())['data'][s]['candidates'][str(cut)]
    return np.array(Y['W'])
def freeze(s):
    q={}
    options=(0,10)
    for cut in options:
        W=source(s,cut)
        q[cut]=multiplier(W,s,cut)
        print(s,cut,q[cut],flush=True)
    return q
def constraint(s,stat,a):
    G=[np.linalg.inv(source(s,cut))/stat[cut]['factor']for cut in (0,10)]
    P=(1-a)*G[0]
    P[10:,10:]+=a*G[1]
    M=np.zeros((30,30))
    M[:10,:10]=np.diag(1/(weights[:10]*np.exp(2*delta(s))))
    return P,a*M
def contact_bound(s,sub=16):
    B=controls(sub)
    op=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
    rows=json.loads((hereb/'contacts.json').read_bytes())
    F=sum(np.sqrt(grams(np.asarray(rows[tag]),B)).sum(axis=0)for tag in lag.parts(s))
    t,w=weight(sub)
    return float(np.linalg.norm(op[:,7])*((np.exp(delta(s)*t)*F.reshape(-1))@w))
def replay(s,ang,rh):
    gap=verify(s)
    stats=freeze(s)
    by,op=main_terms(ang,s)
    parts={tag:pieces(ang,rh,s,tag)[0]for tag in by}
    contact=contact_bound(s)
    results={}
    for a in (0.,.02,.04):
        q=timed.dynamic_rows(s,parts,op,constraint(s,stats,a))
        r=np.linalg.norm(sum(q.values()))+contact
        results[str(a)]=dict(cost=r,rows={k:x.tolist()for k,x in q.items()})
        print(s,a,r,flush=True)
    return dict(frequency=stats,test=gap,contact=contact,trials=results,best=min(x['cost']for x in results.values()))
def check(q):
    for s,d in q.items():
        freq=freeze(s)
        for cut,a in freq.items():
            for k,v in a.items():np.testing.assert_allclose(v,d['frequency'][str(cut)][k],rtol=1e-7,atol=1e-12)
        np.testing.assert_allclose(contact_bound(s),d['contact'])
        for a,v in d['trials'].items():
            np.testing.assert_allclose(np.linalg.norm(np.sum(list(v['rows'].values()),axis=0))+contact_bound(s),v['cost'])
        assert d['best']==min(v['cost']for v in d['trials'].values())
if __name__=='__main__':
    p=hereb/'dilation.json'
    if len(sys.argv)>1:
        q={s:replay(s,Path(sys.argv[1]),Path(sys.argv[2]))for s in 'ad'}
        if '--store'in sys.argv:
            with p.open('x')as h:json.dump(q,h,indent=1);h.write('\n')
        if p.exists():
            prev=json.loads(p.read_bytes())
            for s,d in q.items():
                np.testing.assert_allclose(d['best'],prev[s]['best'],rtol=1.e-6)
    else:check(json.loads(p.read_bytes()))
