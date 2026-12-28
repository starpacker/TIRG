"""Exact Gaussian low triad vertex derivative, existing static loop/measure correction only.
Not full weak g²u physical response, no simulation.
"""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json
from low_triad_kernel import Iv,h,exp_iv,I1,I2
# triad output ordered coefficients in b,c,e order
def full(m,Ke,a):
    qb,qc,qe=(F(K)+m for K in (18,45,Ke));sb,sc,se=1/qb,1/qc,1/qe
    Q=qb+qc+qe; Ab,Ac=2*qb,2*qc;S=sb*sc*se
    x,y,z=a
    m1=4*S*(qb*x+qc*y+qe*z)/Q
    m2=m1*(x*sc+y*sb)/(qb+qc)
    return (exp_iv(Ac)-exp_iv(Ab))*m2+2*m1*(I1(Ac,Q)*(y*sb)-I1(Ab,Q)*(x*sc))+8*I2(Ac,Q,Ab)*(y*(z*sc+y*se)*sb**2-x*(z*sb+x*se)*sc**2)
def sqrt_iv(x):
    d=10**12;s=isqrt(x*d*d);return Iv(F(s,d),F(s+1,d))
def main():
    data=json.loads(Path('tirg_weak_gu_renormalized_lowscore/LEDGER.json').read_text())
    out={}
    for ms,l in data['results'].items():
        m=F(ms);out[ms]={}
        for chart in ['beta','pureJ']:
            terms=[];total=Iv(0);surface=Iv(0)
            for key,Ke,idx in [('short',9,(1,2,0)),('long',117,(1,2,3))]:
                Ks=(18,45,Ke);Ksum=sum(Ks)
                a=tuple(F(Ksum,2)-K for K in Ks) if chart=='beta' else tuple(F(K-Ksum)for K in Ks)
                grad=[]
                for i in range(3):
                    j=tuple(F(z==i)for z in range(3))
                    grad.append(full(m,Ke,tuple(x+y for x,y in zip(a,j)))-full(m,Ke,a)-full(m,Ke,j))
                sign=1 if chart=='beta' else -1
                rr=[Iv(*map(F,l['charges'][i]['renormalized_interval']))*sign for i in idx]
                bb=[Iv(F(314159,100000),F(3927,1250))*sqrt_iv(K//9)*(F(sign,18)) for K in Ks]
                v=sum((x*y for x,y in zip(grad,rr)),Iv(0));bs=sum((x*y for x,y in zip(grad,bb)),Iv(0))
                total+=v;surface+=bs
                terms.append(dict(triad=key,base_ordered_coeff=list(map(str,a)),derivative=[x.json()for x in grad],complete_vertex_residual=v.json(),surface=bs.json()))
            out[ms][chart]=dict(terms=terms,total=total.json(),surface=surface.json())
            print(ms,chart,'total',total.json()['decimal'],'surface',surface.json()['decimal'])
    Path(__file__).with_name('LOW_VERTEX_BOUNDARY.json').write_text(json.dumps({'scope':'Gaussian low-source quadratic coefficient derivative for exact loop-induced effective vertex, not full g²u movie', 'results':out},indent=2)+'\n')
if __name__=='__main__':main()
