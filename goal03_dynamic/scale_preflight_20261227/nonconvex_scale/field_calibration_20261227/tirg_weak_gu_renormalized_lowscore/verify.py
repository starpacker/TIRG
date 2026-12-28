"""Exact rational ledger for static weak-gu low-charge residual; no physical simulation."""
from fractions import Fraction as F
from math import isqrt, ceil
import json
from pathlib import Path
M=20
SCALE=10**14
PI_LO=F(314159,100000); PI_HI=F(314160,100000)
# Proof: use delta=1>sqrt(3)/2 and cubical integral bound.
LATTICE_TAIL=(F(M+1,M)**4)*4*PI_HI/F(M-1)
masses=[F('2.974'), F('2.9078145815721927')]
charges=[(0,1,0),(1,1,0),(1,2,0),(2,3,0)]
points=[(i,j,k) for i in range(-M,M+1) for j in range(-M,M+1) for k in range(-M,M+1) if i*i+j*j+k*k<=M*M]
def floor_frac(f, scale=SCALE): return f.numerator*scale//f.denominator
def ceil_frac(f, scale=SCALE): return -((-f.numerator*scale)//f.denominator)
def outward(f,sign,scale=10**10):
    return str(F(floor_frac(f,scale) if sign<0 else ceil_frac(f,scale),scale))
def sqrt_bounds(n,scale=10**8):
    a=isqrt(n*scale*scale)
    return F(a,scale),F(a if a*a==n*scale*scale else a+1,scale)
res={}
for m in masses:
    denom=m.denominator
    mn=m.numerator
    out=[]
    for a in charges:
        a2=sum(x*x for x in a)
        qa_num=9*a2*denom+mn
        lo=hi=0
        for p in points:
            p2=sum(x*x for x in p); k2=sum((x+y)**2 for x,y in zip(p,a))
            qp=9*p2*denom+mn; qk=9*k2*denom+mn
            num=denom*(3*qa_num*(qp+qk)-(qp-qk)**2)
            den=4*(qp+qk+qa_num)*qp*qk
            assert num>0 and den>0
            vlo=num*SCALE//den
            vhi=(num*SCALE+den-1)//den
            lo+=vlo;hi+=vhi
        qa=F(qa_num,denom)
        rlo,rhi=sqrt_bounds(a2)
        # Use upper rational radius, <= M/2 here.
        assert rhi<=F(M,2)
        tail=qa/(108*(1-rhi/M)**2)*LATTICE_TAIL
        slo=F(lo,SCALE); shi=F(hi,SCALE)+tail
        blo=PI_LO*rlo/18; bhi=PI_HI*rhi/18
        lower=slo+blo;upper=shi+bhi
        out.append({"a":a,"q_a":str(qa),"points":len(points),"bulk_partial_interval":[str(slo),str(F(hi,SCALE))],"tail_upper":str(tail),"boundary_interval":[str(blo),str(bhi)],"renormalized_interval":[outward(lower,-1),outward(upper,1)],"decimal_interval":[float(lower),float(upper)]})
    for i in range(len(out)-1):
        assert F(out[i]["renormalized_interval"][1])<F(out[i+1]["renormalized_interval"][0]), (m,out[i],out[i+1])
    triad={}
    for label, inds in [("difference",(0,1,2)),("sum",(1,2,3))]:
        q=[F(out[i]["q_a"]) for i in inds]
        vals=[tuple(F(c) for c in out[i]["renormalized_interval"]) for i in inds]
        bounds=[sum(qq*v[t] for qq,v in zip(q,vals))/(3*sum(q)) for t in (0,1)]
        triad[label]={"indices":inds,"interval":[outward(bounds[0],-1),outward(bounds[1],1)],"decimal_interval":[float(v) for v in bounds]}
    assert F(triad["difference"]["interval"][1])<F(triad["sum"]["interval"][0])
    res[str(m)]={"charges":out,"strictly_ordered":True,"triad_residual":triad,"triads_strictly_separated":True}
print(json.dumps({"M":M,"pi_interval":[str(PI_LO),str(PI_HI)],"lattice_tail_bound":str(LATTICE_TAIL),"results":res},indent=2))
