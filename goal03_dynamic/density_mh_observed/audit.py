"""Deterministic orbit check with positive empty-move mass and a noisy five-frame channel."""
from power import *
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement
def orbit_check():
    # A finite MH calibration; a rejected point is never a new state.
    states=range(4)
    passive=[[0,7,3,1],[1,0,7,3],[3,1,0,7],[7,3,1,0]]
    active=[[0,5,1,5],[3,0,2,6],[4,3,0,4],[1,7,3,0]]
    w=(4,3,5,2)
    K=[[F()for j in states]for i in states]
    for i,j in product(states,repeat=2):
        if i!=j:
            K[i][j]=F(active[i][j],11)*min(1,F(passive[j][i]*w[j],passive[i][j]*w[i]))
    for i in states:K[i][i]=1-sum(K[i])
    assert all(x>0 for row in K for x in row)
    nu=[F(i,sum(w))for i in w]
    for _ in range(48):
        nu=[sum(nu[i]*K[i][j]for i in states) for j in states]
    def dec(x):return D(x.numerator)/D(x.denominator)
    def jump(i,j):return dec((K[i][j]*w[i])/(K[j][i]*w[j])).ln()
    p={}
    for path in product(states,repeat=5):
        p[path]=dec(nu[path[0]]*prod(K[i][j]for i,j in zip(path,path[1:])))
    b={x:(u-p[x[::-1]])/(u/p[x[::-1]]).ln()if u!=p[x[::-1]] else u for x,u in p.items()}
    dc=Counter();yout=Counter();bad=Counter();mix=Counter()
    full=cost=naive=D(0)
    def rej(x):return dec(prod(K[i][j]for i,j in zip(x,x[1:])if i==j))
    for x,u in p.items():
        g=tuple(i^1 for i in x)
        L=(u/p[x[::-1]]).ln()
        d,b0=b[x],b[g]
        a=sum((jump(i,j)-jump(i^1,j^1))/2 for i,j in zip(x,x[1:]))
        t=L-a+a*(d-b0)/(d+b0)
        R=d/rej(x);S=b0/rej(g)
        t0=L-a+a*(R-S)/(R+S)
        full+=u*L;cost+=d*t*t/2;naive+=d*t0*t0/2
        obs=tuple(i//2 for i in x)
        dc[obs]+=d*t;mix[obs]+=d;bad[obs]+=d*t0;yout[obs]+=u
    assert max(abs(yout[o]-yout[o[::-1]]-v)for o,v in dc.items())<D('1e-50')
    missing=max(abs(yout[o]-yout[o[::-1]]-v)for o,v in bad.items())
    assert missing>D('.000001')
    cond=sum(v*v/(2*mix[o])for o,v in dc.items())
    km=Counter()
    for o,u in yout.items():
        for y in product((0,1),repeat=5):km[y]+=u*prod(D('.93')if v==j else D('.07')for v,j in zip(o,y))
    kl=sum(u*(u/km[y[::-1]]).ln()for y,u in km.items())
    assert 0<kl<cond<=cost
    return {k:str(y.quantize(D('1e-20')))for k,y in
       [('full',full),('projected_lift',cost),('conditioned',cond),('noisy',kl),('drop_rejection_defect',missing)]}
def charges():
    # Unoriented three-slot expansion, no output selected until momentum closure.
    vis=set(a)|set(map(neg,a))
    old=Counter()
    from itertools import permutations
    for i,j in combinations_with_replacement(modes,2):
        k=neg(add(i,j))
        if k not in modes or k<j:continue
        sub=Counter(min(t,neg(t))for t in (i,j,k)if t not in vis)
        odds=sum(x%2 for x in sub.values())
        for _,p,q in set(permutations((i,j,k))):
            if sum(x*y for x,y in zip(p,q)):old[str(odds)]+=1
    assert old==result()['hidden_odd_labels']
if __name__=='__main__':
    charges()
    with localcontext()as ctx:
        ctx.prec=64
        row=orbit_check()
    print(row)
    path=folder/'audit.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(row,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==row
