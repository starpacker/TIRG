"""Synchronous angular split using both global spectral and projected zero-mode costs."""
from angular import *
sign=read('../stein/signed.json')['bounds']
@lru_cache(None)
def zero(p):
    a=[root(F(G[0][0],factorial(d)*table['scale']**4)) for d,G in enumerate(table['gram'])]
    return (root(hermite(a,p//2)[-1],p)+F(stats[str(p)]['error']))/F('1.539')
def combined(p,t):
    hs=F(sign[str(p)]['HS'])
    op=F(sign[str(p)]['op'])
    u=powrat(1/(1+9*t),p-2,p)
    return hs**2+(p-2)*(u*op**2+(1-u)*min(op,zero(p))**2)
def trial():
    return {p:dict(zero=out(zero(p)),joint=row(p,combined),
            signed=one(p,sign[str(p)]['HS'],sign[str(p)]['op'])) for p in range(2,15,2)}
if __name__=='__main__':print(json.dumps(trial(),indent=2))
