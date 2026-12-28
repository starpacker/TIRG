"""Exact Gaussian zero-mediated pure J power bilinear, formal coeff only."""
from fractions import Fraction as F
from low_triad_kernel import Iv,exp_iv,I1,I2
from low_vertex_boundary import full,sqrt_iv
import json
from pathlib import Path
pi=Iv(F(314159,100000),F(3927,1250))
def zero(m,params):
    ab,ac,bb,bc=params # ordered coefficients C_i(0,i), C_0(i,-i)
    qb,qc,q0=18+m,45+m,m
    sb,sc,s0=1/qb,1/qc,1/q0
    Ab,Ac=2*qb,2*qc
    mb=(2*bb*sb**2+4*ab*s0*sb)/(q0+Ab)
    mc=(2*bc*sc**2+4*ac*s0*sc)/(q0+Ac)
    m2=2*(ab*sb*mc+ac*sc*mb)/(qb+qc)
    stat=(exp_iv(Ac)-exp_iv(Ab))*m2
    first=4*(I1(Ac,q0)*(ac*sc*mb)-I1(Ab,q0)*(ab*sb*mc))
    second=8*I2(Ac,q0,Ab)*(ac*sc*bb*sb**2-ab*sb*bc*sc**2)
    return stat+first+second
def main():
    out={}
    base=tuple(map(F,(-18,-45,-36,-90)))
    # m=1 check vs archived full minus short/long
    z=zero(F(1),base)
    print('m=1 zero',z.json()['decimal'])
    fullsum=z
    for Ke in [9,117]:
        Ks=(18,45,Ke);a=tuple(F(k-sum(Ks))for k in Ks)
        fullsum+=full(F(1),Ke,a)
    print('m=1 total',fullsum.json()['decimal'])
    for m in [F(1487,500),F(29078145815721927,10000000000000000)]:
        grad=[]
        for i in range(4):
            d=tuple(F(j==i)for j in range(4))
            grad.append(zero(m,tuple(x+y for x,y in zip(base,d)))-zero(m,base)-zero(m,d))
        lb,lc=sqrt_iv(2),sqrt_iv(5)
        # A+B output i from 0,i: -(pi/18)(|i|+2|i|); output0 from i,-i: -(pi/18)(2|i|)
        corr=[-pi*lb/6,-pi*lc/6,-pi*lb/9,-pi*lc/9]
        surf=sum((x*y for x,y in zip(grad,corr)),Iv(0))
        out[str(m)]=dict(base=zero(m,base).json(),derivative=[x.json()for x in grad],outer=surf.json())
        print(m,'zero outer',surf.json()['decimal'])
    Path(__file__).with_name('ZERO_MEDIATED_KERNEL.json').write_text(json.dumps({'scope':'Gaussian zero-mediated weak g² coefficient and effective gu outer derivative, no simulation','m1_total':fullsum.json(),'results':out},indent=2)+'\n')
if __name__=='__main__':main()
