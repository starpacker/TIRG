"""Exact zero-mediated Gaussian weak pair kernel and surface quadratic derivative."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'tirg_weak_gu_finite_h_ledger'))
from low_triad_kernel import Iv,I1,I2,exp_iv
from low_vertex_boundary import sqrt_iv

def zkernel(m,Ab,Ac,Gb,Gc):
    qb,qc,q0=F(18)+m,F(45)+m,m;sb,sc,s0=1/qb,1/qc,1/q0;ab,ac=2*qb,2*qc
    mb=(2*Gb*sb**2+4*Ab*s0*sb)/(q0+ab)
    mc=(2*Gc*sc**2+4*Ac*s0*sc)/(q0+ac)
    mu2=4*(Ab*sb*mc+Ac*sc*mb)/(ab+ac)
    return (exp_iv(ac)-exp_iv(ab))*mu2+4*(I1(ac,q0)*(Ac*sc*mb)-I1(ab,q0)*(Ab*sb*mc))+8*I2(ac,q0,ab)*(Ac*Gb*sc*sb**2-Ab*Gc*sb*sc**2)

def boundary_zero(m):
    base=tuple(F(x) for x in [-18,-45,-36,-90])
    weights=[]
    for i in range(4):
        v=tuple(F(j==i) for j in range(4))
        weights.append(zkernel(m,*(a+b for a,b in zip(base,v)))-zkernel(m,*base)-zkernel(m,*v))
    pi=Iv(F(314159,100000),F(314160,100000));b,c=sqrt_iv(2),sqrt_iv(5)
    delta=[-pi*b/6,-pi*c/6,-pi*b/9,-pi*c/9]
    return sum((w*d for w,d in zip(weights,delta)),Iv(0)),weights

if __name__=='__main__':
    out={}
    for m in [F(1),F('2.974'),F('2.9078145815721927')]:
        z=zkernel(m,*[F(i) for i in [-18,-45,-36,-90]])
        dz,w=boundary_zero(m)
        out[str(m)]={"base_zero_channel":z.json(),"boundary_derivative":dz.json(),"weights":[x.json() for x in w]}
        print(m,'zero',z.json()['decimal'],'boundary_zero',dz.json()['decimal'])
    Path(__file__).with_name("ZERO_CHANNEL_LEDGER.json").write_text(json.dumps(out,indent=2)+'\n')
