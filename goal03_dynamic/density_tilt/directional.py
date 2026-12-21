"""Directional certificate for a tilted remainder, conditional on one unproved form ratio."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from math import factorial,prod
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as c
j=c.j
assert __debug__
def coeff(H):
    assert 1<=len(H)<=4
    if len(H)==1:return c.S.bias
    if len(H)==2:return c.S.lin/2
    if len(H)==4:return -F(1,24)
    K=[(c.q[i]-1487)//500 for i in H]
    m=c.S.m
    return sum((m+r)*(sum(K)-2*r) for r in K)/sum(m+r for r in K)/300-c.S.beta/6
def projected():
    cols,t=c.assemble_input()
    direct=c.read('density_flow/directions')['current']['direction']
    assert len(cols)==len(direct)
    weights=[F(v) for v in direct]
    raw,d=c.expanded(cols,t,[c.floor_int(c.scale*x/10**6) for x in weights])
    form=c.read('density_form/checked')
    P=c.read('density_flow/threshold')['rows']['current']
    center=F(raw[b'']*10**6,d)
    assert center>=F(P['center'])
    cross=F()
    sd=F()
    sn=F()
    for H,a in raw.items():
        if not H or not a:continue
        den=prod(c.q[i] for i in H)
        n=10**12*a*a*c.mul(H)*500**len(H)
        squared=F((n*10**36-1)//(d*d*den*c.orbit(H))+1,10**36)
        sd+=squared
        sn+=squared*500/c.rate(H)
        if len(H)<=4:
            # Factorials and orbit multiplicity cancel between scalar coefficient and variance.
            cross+=F(10**6*a*factorial(len(H))*500**len(H),d*den)*coeff(H)
    eps=F('1e-20')
    assert eps**2>sum(10**12*(b-a)**2*c.S.var(c.dec(H)) for H,(a,b) in t.items())
    assert all(len(H)>4 for H in t if H not in tuple(cols[:7])) # hold for extra rows
    return dict(center=center,cross=cross-j.root(F(form['h_norm2'][1]))*eps,
        sd=j.root(sd)+eps,sn=j.root(sn)+eps)
def run():
    P=projected()
    a=F('.74')
    form=c.read('density_form/checked')
    assert a==F(form['a'][0])==F(form['a'][1])
    r=j.root(F(form['residual2_upper'][1]))
    d=F(c.read('signed_caps/checked')['additional']['72']['partial_lower'])*10**6
    budget=d+P['center']+a*P['cross']
    assert budget>0
    cap=1-P['sn']*r/budget
    def case(u,opt):
        # exp(u/2) from 10 terms + two times the next term
        y=u/2
        z=sum(y**i/factorial(i) for i in range(10))+2*y**10/factorial(10)
        dev=z-1
        assert 0<=y<=1 and dev<1
        b=F(1,4)
        s=P['sn']+dev*P['sd']*j.root(1/(c.S.m*(1-dev*dev)))
        g=r*z
        e=F(opt)
        Q=g*(1+j.root(1+(1-e)/b))/(2*(1-e))
        assert budget>s*Q
        return dict(clip=str(u),b=str(b),eta=str(e),energy_root=j.upper(Q),direction_norm=j.upper(s),
                conditional_partial_lower=j.lower(budget-s*Q))
    return dict(unit='1e-6',center=j.lower(P['center']),F_cross=j.lower(P['cross']),
            sd=j.upper(P['sd']),negative_sobolev=j.upper(P['sn']),
            corrected_margin=j.lower(budget),eta_unweighted_strict_below=j.lower(cap),
            tilted=[case(F('.1'),'.94'),case(F('.02'),'.958')],form_established=False)
if __name__=='__main__':print(json.dumps(run(),indent=1))
