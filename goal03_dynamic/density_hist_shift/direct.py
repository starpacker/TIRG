"""A deliberately direct shift bound for the genuine histories, using stationary moments."""
from cheap import *
from transfer import diff
@lru_cache(None)
def jac(i):
    # derivative of D along the i direction in complexified real space
    e1=F('1.974')-(F('.824')**2+sum(1/v for v in q.values()))/2
    r=[e1**2,F(),F()]
    for a in K:
        b=diff(a,i)
        if b in K:
            r[1]+=4*(F(K[i]+K[b]-K[a],100)-F('.412'))**2/q[b]
        for j in K:
            l=diff(b,j)
            if l in K:r[2]+=F(1,2)/(q[j]*q[l])
    return tuple(r)
def moment4(ranks):
    return sq(sq(sq(1+sigma**2)))*sum(sq(a*7**j)for j,a in enumerate(ranks))
def estimate(h,W,s):
    kp=[[F()for _ in range(3)]for _ in h]
    for (n,I),x in W.items():
        rate=sum(q[h[j]]for j in I)
        for i in I:kp[i][n-1]+=x*q[h[i]]/rate**2
    price=F()
    for i,rank in zip(h,kp):
        D=moment4(energy(orbit(i),1))
        m=moment4(jac(orbit(i)))/sq(4*q[i],False)
        price+=moment4(rank)*(D+(sq(F(3))+(s<0))*m)
    return 2*price**2
def run_case():
    assert all(sum(jac(orbit(i)))>0 for i in K)
    # For t>=.008 use 1-exp(-x)>=x/(1+x). Pay only the isolated It? term.
    inc=min(sq(sum(jac(orbit(i)))/sum(energy(orbit(i),0))/(250+4*q[i]),False)for i in K)
    data=load('density_hist_shift/checked.json')
    result={'half_interval_gain':fmt(inc,False)}
    for cam in 'AB':
        prices={}
        for tag,s in [('positive',1),('negative',-1)]:
            p=sum(estimate(*atoms(cam,s,k),s) for k in directions(cam))
            cap=F(data[cam][tag]['floor'])*(1+(1+inc)**2)/2
            assert cap>F(data[cam][tag]['previous'])
            if s<0:p=(sq(p)+2*sq(tau2/3))**2
            prices[tag]=dict(direct_upper=fmt(p),split_floor=fmt(cap,False))
        prices['history_upper']=fmt((F(prices['positive']['direct_upper'])+F(prices['negative']['direct_upper']))/2)
        result[cam]=prices
    return result
if __name__=='__main__':
    file=here/'bounds.json'
    d=run_case()
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as f:json.dump(d,f,indent=2);f.write('\n')
    else:assert json.loads(file.read_bytes())==d
    print(json.dumps(d,indent=2))
