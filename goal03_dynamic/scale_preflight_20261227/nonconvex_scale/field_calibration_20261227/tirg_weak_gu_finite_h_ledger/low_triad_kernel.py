"""Exact rational OU source bilinear kernel, no physical integration.
One nonzero neutral triad and its conjugate. Fixed h=.004.
"""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
import hashlib
class Iv:
    def __init__(self,l,u=None):self.l=F(l);self.n=self.l if u is None else F(u)
    def __add__(self,o):
        o=o if isinstance(o,Iv) else Iv(o)
        return Iv(self.l+o.l,self.n+o.n)
    __radd__=__add__
    def __neg__(self):return Iv(-self.n,-self.l)
    def __sub__(self,o):return self+-o
    def __mul__(self,o):
        if isinstance(o,Iv):
            x=[self.l*o.l,self.l*o.n,self.n*o.l,self.n*o.n]
            return Iv(min(x),max(x))
        return Iv(min(self.l*o,self.n*o),max(self.l*o,self.n*o))
    __rmul__=__mul__
    def __truediv__(self,o):return self*F(1,o)
    def json(self):return dict(exact=[str(self.l),str(self.n)],decimal=[float(self.l),float(self.n)])
h=F(1,250)
@lru_cache(None)
def exp_iv(a):
    t=F(1);s=t;prev=s;x=a*h
    for j in range(1,81):
        t*=(-x)/j;prev=s;s+=t
    assert x<80
    return Iv(prev,s)
def I1(a,b):
    if a==b:return exp_iv(a)*h
    return (exp_iv(a)-exp_iv(b))/(b-a)
def I2(a,b,c):
    a,b,c=sorted((a,b,c))
    if a==c:return exp_iv(a)*(h*h/2)
    if a==b:return (exp_iv(a)*h-I1(a,c))/(c-a)
    if b==c:return (I1(a,c)-exp_iv(c)*h)/(c-a)
    return (I1(a,b)-I1(b,c))/(c-a)
def kernel(m,Kh):
    Kb,Kc=18,45
    qb,qc,qe=(F(x)+m for x in (Kb,Kc,Kh))
    sb,sc,se=1/qb,1/qc,1/qe
    Q=qb+qc+qe;Ab,Ac=2*qb,2*qc
    Kbar=(qb*Kb+qc*Kc+qe*Kh)/Q
    vb,vc,ve=(Kbar-K for K in (Kb,Kc,Kh))
    assert qb*vb+qc*vc+qe*ve==0
    S=sb*sc*se
    # active vertex B_i = v_i+3r on this ordered triad. Extract r-linear g².
    m2r=12*S*(vb*sc+vc*sb)/(qb+qc)
    stat=(exp_iv(Ac)-exp_iv(Ab))*m2r
    first=24*S*(I1(Ac,Q)*(vc*sb)-I1(Ab,Q)*(vb*sc))
    second=24*I2(Ac,Q,Ab)*(sb**2*((ve+vc)*sc+2*vc*se)-sc**2*((ve+vb)*sb+2*vb*se))
    out=stat+first+second
    # pure gradient and pure current g² contribution check by complete one-triad formula
    def full(a,b,c):
        # a output b, b output c, c output hidden; tilted density stationary first moment T
        m1=4*S*(qb*a+qc*b+qe*c)/Q
        m2=m1*(a*sc+b*sb)/(qb+qc)
        return (exp_iv(Ac)-exp_iv(Ab))*m2+2*m1*(I1(Ac,Q)*(b*sb)-I1(Ab,Q)*(a*sc))+8*I2(Ac,Q,Ab)*(b*(c*sc+b*se)*sb**2-a*(c*sb+a*se)*sc**2)
    pure_v=full(vb,vc,ve);pure_grad=full(F(3),F(3),F(3));both=full(vb+3,vc+3,ve+3)
    assert pure_v.l<=0<=pure_v.n and pure_grad.l<=0<=pure_grad.n
    diff=both-pure_v-pure_grad-out
    assert diff.l<=0<=diff.n
    return dict(stat=stat,first=first,second=second,total=out,pure_v=pure_v,pure_grad=pure_grad)
def main():
    ledger=Path('tirg_weak_gu_renormalized_lowscore/LEDGER.json')
    raw=ledger.read_bytes()
    data=json.loads(raw)
    result={}
    for ms,l in data['results'].items():
        m=F(ms)
        terms=[];combined=Iv(0);boundary=Iv(0)
        for key,Kh,absq in [('difference',9,(2,5,1)),('sum',117,(2,5,13))]:
            k=kernel(m,Kh)
            r=Iv(*map(F,l['triad_residual'][key]['interval']))
            val=k['total']*r
            # isolate strictly positive sharp boundary contribution to static score
            # r_boundary = pi/(54Q) sum q_i |i|
            from math import isqrt
            def sqrt_iv(x):
                scale=10**12;s=isqrt(x*scale**2)
                return Iv(F(s,scale),F(s+1,scale))
            qs=[F(9*z)+m for z in absq]
            rb=Iv(F(314159,100000),F(3927,1250))*sum((sqrt_iv(z)*q for z,q in zip(absq,qs)),Iv(0))/(54*sum(qs))
            bound=k['total']*rb
            boundary+=bound;combined+=val
            terms.append(dict(triad=key,kernel={a:b.json()for a,b in k.items()},residual=r.json(),component=val.json(),boundary_residual=rb.json(),boundary_component=bound.json()))
        result[ms]=dict(terms=terms,combined_component=combined.json(),combined_boundary=boundary.json())
    dest=Path(__file__).with_name('LOW_TRIAD_KERNEL.json')
    payload=dict(scope='Gaussian OU weak g² bilinear kernel of current and prescribed static score derivative; all time placements within this component, NOT full g²u actual movie',h=str(h),ledger_sha256=hashlib.sha256(raw).hexdigest(),results=result)
    dest.write_text(json.dumps(payload,indent=2)+'\n')
    for ms,l in result.items():
       print(ms)
       for t in l['terms']:print(t['triad'],t['kernel']['total']['decimal'],t['component']['decimal'],t['boundary_component']['decimal'])
       print('combined',l['combined_component']['decimal'], 'boundary',l['combined_boundary']['decimal'])
if __name__=='__main__':main()
