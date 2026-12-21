"""Cross-check the fourth-moment native kernel in the ordinary Gaussian basis."""
from exact import *
from functools import lru_cache
@lru_cache(None)
def convert(H,sign):
    # sign=-1 sends Wick words to ordinary monomials, +1 the other way.
    if not H:return {():1}
    j,*P=H;P=tuple(P)
    d=Counter()
    for k,v in convert(P,sign).items():d[(j,)+k]+=v
    for i,k in enumerate(P):
        if j+k==122:
            for w,x in convert(P[:i]+P[i+1:],sign).items():d[w]+=sign*x
    return d
def audit(api,W):
    selected=set((a,c,d,(0,0,0),(0,1,0),(-1,0,1)))
    selected|={neg(k)for k in selected}
    Z={H:y for H,y in marked(W,-1).items()if set(H)<=selected}
    out=fourth(api,Z)
    h=Counter()
    for H,v in Z.items():
        z=v*v*grid**2/prod(q[k]for k in H)
        r=isqrt(z.numerator//z.denominator)
        u=(r+int(z>(r+F(1,2))**2))*(1 if v>=0 else -1)
        for k,x in convert(tuple(idx[t]for t in H),-1).items():h[k]+=u*x
    ord2=Counter()
    for (u,v),(w,x)in product(h.items(),repeat=2):
        ord2[tuple(sorted(u+tuple(122-i for i in w)))]+=v*x
    Z2=Counter()
    for H,v in ord2.items():
        for w,x in convert(H,1).items():Z2[w]+=v*x
    vals=Counter()
    for H,v in Z2.items():vals[len(H)]+=v*v*prod(fac(j)for j in Counter(H).values())
    assert {str(i):fmt(F(vals[i],grid**4))for i in range(2*max(map(len,Z))+1)}=={d:v['v4']for d,v in out['records'].items()}
    print('input',W,'words',len(Z),'normal products',len(ord2),'rank',max(vals))
if __name__=='__main__':
    with tool()as api:
        for W in [X,Y]:audit(api,W)
    for label in ['F0','G0']:
        v=load('density_phase_reverse/exact.json')[label];d=load('density_phase_reverse/direct.json')[label]
        assert F(v['gauss4'])<F(d['mom4'])and F(v['norm'])<F(d['mu'])
    assert F(v['norm'])<F('.11')
