"""Endpoint relative entropy and stationary mutual information constants."""
from fractions import Fraction as F
from pathlib import Path
import json
from math import ceil
from drift import sqrt, exp, S, run as check
here=Path(__file__).resolve().parent
def up(x):return format(ceil(x*10**12)//10**12,'d')+'.'+format(ceil(x*10**12)%10**12,'012d')
def run():
    receipt=check()
    assert json.loads(json.dumps(receipt))==json.loads((here/'drift.json').read_text())
    rate=F(receipt['drift']['rate'])
    (a,b,k),(c,d,s)=[list(map(F,w)) for w in receipt['drift']['specs']]
    assert b==0 and a<F('9.5626') and c/9+d<=F('.2')
    eta=exp(-k,True)/(1-a/F('9.5626'))**61+exp(F('22.321')-s,True)
    data=json.loads((here.parent/'stein_diss/block.json').read_text())
    w2=F(data['2']['root']['upper'])
    w4=F(data['4']['root']['upper'])
    mix=F(data['2']['1']['upper'])
    t=[0,*S.values()]
    q=[i+F('2.974') for i in t]
    shift=F('.824')
    sigma=sum(1/a for a in q)
    gamma4=sqrt(sqrt(sigma**2+2*sum(1/a**2 for a in q)))
    m2=sigma+w2**2+2*sqrt(mix*sum(1/(a*(1+b)) for a,b in zip(q,t)))
    m4=(gamma4+w4)**4
    pair4=(sqrt(F(2))*gamma4+2*w4)**4
    abs2=m2+shift**2+2*shift*w2
    abs4=(sqrt(sqrt((sigma+shift**2)**2+2*sum(1/a**2 for a in q)+4*shift**2/q[0]))+w4)**4
    pi2=F('3.37')
    pi4=F(34)
    costs={}
    for name,l,u in [('center',m2,m4),('stationary_pair',2*m2,pair4),('gibbs_pair',abs2+pi2,abs4+pi4+(2*pi2+4)*abs2)]:
        costs[name]=dict(distance2=up(l),distance4=up(u),
                        C=up(rate/4*(l+sqrt(u*eta))),
                        C090=up(F('1.4')/4*sqrt(u*(1+F(16,148)))))
    return dict(rate=str(rate),eta=up(eta),cases=costs)
if __name__=='__main__':print(json.dumps(run(),indent=1))
