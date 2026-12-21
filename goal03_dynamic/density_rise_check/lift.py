"""Rates valid for every zero-momentum input, including words with no original roots."""
from small import *
def rates(n,r):
    factors={}
    for i in classes:
        val=factorial(r)*comb(n+r-1,r)*sum(v*500/((n-1)*1487+s)for s,v in slot(num[i],r).items())
        factors[str(i)]=val
    best=max(factors,key=factors.get)
    return dict(worst=best,upper=up(root(factors[best])),by_orbit={k:up(root(z))for k,z in factors.items()})
def run():
    return {f'{n}_{n+r-1}':rates(n,r)for n in [7,8,9,10]for r in [2,3]}
if __name__=='__main__':
    d=run()
    for k,y in d.items():print(k,y['upper'])
    dump(d,'lift.json')
