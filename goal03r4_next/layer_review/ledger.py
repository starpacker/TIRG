"""Recompute the T4 Hermite defects by a positive series and check all four signs."""
from transport import *
from math import factorial
def hermite():
    sys.path.insert(0,str(here.parents[1]/'goal03r3/source_fix'))
    import t4_check as T
    iv.dps=58
    def delta(y):
        c=rr(min(y,F(9,10)))/32
        x=rr(y)/32
        return [sum(((iv.sqrt(x)**j-iv.sqrt(c)**j)**2 if j<=4 else c**j)/factorial(j)
                    for j in range(1,25) if j%2==q) for q in range(2)]
    hi=[R(0),R(0)]
    u=[{p:T.paritymoment(p,q).b for p in range(4,26,2)} for q in range(2)]
    for estimates in u:estimates[2]=min(estimates.values())
    steps=[F(0),F(27,100)]
    for t,r in ((1200,5),(3000,20),(6000,100),(14000,500)):
        steps.extend(F(i,1000) for i in range(int(1000*steps[-1])+r,t+1,r))
    for x,y in zip(steps,steps[1:]):
        p=T.prob(x).b
        if F(1,5)<=x<3:p=min(p,rr(rows[int(x*100)]).b)
        factors=[min((v*p**(1-R(2)/j)).b for j,v in b.items()) for b in u]
        assert x<y
        for q,(a,b) in enumerate(zip(delta(x),delta(y))):
            for k in range(2):
                hi[k]+=(b-a+2*(R('.9')/32)**25/factorial(25)).b*factors[q^k]
    t=sum(T.bareu(10*i)**i/factorial(i) for i in range(1,5))+R('1.0191')
    tail=T.prob(F(14))**(R(4)/5)*iv.exp(R('2.172')/5)*t*t
    norms=[iv.sqrt(v+tail).b for v in hi]
    print('positive Hermite, H(.9), even and odd',*norms,flush=True)
    assert norms[0]<R('497e-9') and norms[1]<R('958e-9')
    T.rebase.guard()
def end(path):
    data=path.read_text(encoding='utf8').splitlines()[-1]
    assert data.startswith('receipt ')
    return data[8:]
def price():
    f=json.loads((here.parents[1]/'goal03r3/thermal.txt').read_text(encoding='utf8').splitlines()[-1])['forms']
    signed=json.loads(end(base/'quote.txt'))['angular']
    whole=json.loads(end(layer/'ordered.txt'))
    out=json.loads(end(layer/'quote_layer.txt'))
    ticks=[F(0),F(1,8),F(1)]
    for data in whole:
        k=data['K']
        W,pre,post,m=params(k)
        forward=R(0)
        for q,key in enumerate(('even','odd')):
            src=[F(f[key+str(int(8*w))])**2 for w in ticks]
            t=post[q]/pre[q]
            terms=[]
            for w in ticks:
                v=min(x*(1 if r>=w else w/r) for r,x in zip(ticks,src) if r or r>=w)
                terms.append((8*iv.sqrt(rr(v))+iv.sqrt(48+16*rr(w))*R((497,958)[q])/10**9)**2)
            feasible=[x.b for x,w in zip(terms,ticks) if w>=t]
            for a,x in zip(ticks,terms):
                for b,y in zip(ticks,terms):
                    if a<=t<=b and a<b:
                        feasible.append((rr((b-t)/(b-a))*x+rr((t-a)/(b-a))*y).b)
            forward+=rr(pre[q])*min(feasible)
        assert upper(forward)<=F(data['energy'])
        back=m[0]*F(signed['even2'])+m[1]*F(signed['odd2'])
        assert back==F(data['back'])
        assert F(data['cross'])**2>=(F(data['energy'])+F(data['tail']))*back
        print('front/back, K',k,float(forward.b),float(back))
    cross=min(F(row['cross']) for row in whole)
    mu=(-F(signed['signed'])-cross-F('.000035405'))/10**6
    M=F(end(layer/'second.txt'))
    assert mu==F(out['mean']) and M==F(out['second'])
    assert 2*mu**2/M==F(out['kl'])>F('2.03103099831e-8')
    print('certified A lower, conditional on preceding Gibbs and readout records',float(2*mu**2/M))
if __name__=='__main__':
    assert __debug__
    hermite()
    price()
