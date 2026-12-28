"""Formal pure-J normal-ordered one-loop outer UV leading coefficient.
Fixed low charges, positive-m Gaussian reference. No physical trajectories.
Combines local effective gu quadratic A+B and g²u cubic covariance/mobility.
Does not price finite bulk or true u=1.
"""
from fractions import Fraction as F
from pathlib import Path
import json
from low_triad_kernel import Iv,I1
from low_vertex_boundary import full,sqrt_iv
from zero_mediated_kernel import zero
pi=Iv(F(314159,100000),F(3927,1250))
def main():
    ans={}
    for m in [F(1487,500),F(29078145815721927,10000000000000000)]:
        vertex=Iv(0);per=[]
        for Ke in [9,117]:
            Ks=(18,45,Ke);a=tuple(F(k-sum(Ks))for k in Ks)
            d=[]
            for i in range(3):
                e=tuple(F(j==i)for j in range(3))
                d.append(full(m,Ke,tuple(x+y for x,y in zip(a,e)))-full(m,Ke,a)-full(m,Ke,e))
            lengths=[sqrt_iv(K//9)for K in Ks];L=sum(lengths,Iv(0))
            corr=[-(pi*(li+L))/18 for li in lengths]
            val=sum((x*y for x,y in zip(d,corr)),Iv(0));vertex+=val
            per.append({'hidden_K':Ke,'effective_vertex_surface':val.json()})
        qb,qc=18+m,45+m
        # Direct instant cubic coefficient difference 2*pi/27*(|c|-|b|);
        # mobility -pi/27*(|c|-|b|). Arrow 24 I1 S_b S_c difference/(q_b+q_c).
        factor=I1(2*qb,2*qc)*(8*pi*(sqrt_iv(5)-sqrt_iv(2)))/(9*qb*qc*(qb+qc))
        cubic=2*factor;mob=-factor
        net=vertex+cubic+mob
        zbase=tuple(map(F,(-18,-45,-36,-90)))
        zgrad=[]
        for i in range(4):
            dz=tuple(F(j==i)for j in range(4))
            zgrad.append(zero(m,tuple(x+y for x,y in zip(zbase,dz)))-zero(m,zbase)-zero(m,dz))
        lb,lc=sqrt_iv(2),sqrt_iv(5)
        zcorr=[-pi*lb/6,-pi*lc/6,-pi*lb/9,-pi*lc/9]
        zsurf=sum((x*y for x,y in zip(zgrad,zcorr)),Iv(0))
        ans[str(m)]=dict(vertex_triads=per,vertex_total=vertex.json(),direct_cubic=cubic.json(),mobility_cubic=mob.json(),diffusion_outer_zero='exact D_add−2ℓ O(R^-4) per high mode',net_outer=net.json(),zero_mediated_vertex_outer=zsurf.json(),net_outer_WITH_ZERO=(net+zsurf).json())
        print(m,'vertex',vertex.json()['decimal'],'cubic',cubic.json()['decimal'],'mobility',mob.json()['decimal'],'net with zero',(net+zsurf).json()['decimal'])
    Path(__file__).with_name('PUREJ_OUTER_BOUNDARY.json').write_text(json.dumps({'scope':'normal-ordered formal Gaussian one-loop outer UV coefficient from leading effective drift/noise/memory; not full bulk g²u, nor actual trajectory','results':ans},indent=2)+'\n')
if __name__=='__main__':main()
