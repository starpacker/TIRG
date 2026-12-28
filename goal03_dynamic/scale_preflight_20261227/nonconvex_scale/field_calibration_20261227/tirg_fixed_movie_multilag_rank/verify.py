"""Exact reference OU pure J and lambda source rank on original movie lags."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
sys.set_int_max_str_digits(0)
from itertools import combinations
from math import isqrt
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'tirg_weak_gu_finite_h_ledger'))
from low_triad_kernel import Iv,I1,I2,exp_iv

def power_kernel(m,Ke,a,lag):
    qb,qc,qe=[F(K)+m for K in (18,45,Ke)]
    sb,sc,se=1/qb,1/qc,1/qe;Q=qb+qc+qe;Ab,Ac=2*qb,2*qc;S=sb*sc*se
    x,y,z=a
    m1=4*S*(qb*x+qc*y+qe*z)/Q
    m2=m1*(x*sc+y*sb)/(qb+qc)
    return (exp_iv(lag*Ac)-exp_iv(lag*Ab))*m2+2*m1*lag*(I1(lag*Ac,lag*Q)*(y*sb)-I1(lag*Ab,lag*Q)*(x*sc))+8*lag**2*I2(lag*Ac,lag*Q,lag*Ab)*(y*(z*sc+y*se)*sb**2-x*(z*sb+x*se)*sc**2)

def zero_kernel(m,a,lag):
    A_b,A_c,G_b,G_c=a;q0=m;qb=18+m;qc=45+m
    s0,sb,sc=1/q0,1/qb,1/qc;ab,ac=2*qb,2*qc
    mb=(2*G_b*sb**2+4*A_b*s0*sb)/(q0+ab)
    mc=(2*G_c*sc**2+4*A_c*s0*sc)/(q0+ac)
    mu2=4*(A_b*sb*mc+A_c*sc*mb)/(ab+ac)
    return (exp_iv(lag*ac)-exp_iv(lag*ab))*mu2+4*lag*(I1(lag*ac,lag*q0)*(A_c*sc*mb)-I1(lag*ab,lag*q0)*(A_b*sb*mc))+8*lag**2*I2(lag*ac,lag*q0,lag*ab)*(A_c*G_b*sc*sb**2-A_b*G_c*sb*sc**2)

def full(m,R,lag,J,L,constant=F(0)):
    # Pure J coeff K_i-S, gradient lambda coeff S/2, local cubic gradient constant coeff.
    t=Iv(0)
    for Ke in [9,117]:
        if Ke>9*R*R:continue
        Ks=[18,45,Ke];S=sum(Ks)
        vals=[J*(K-S)+L*F(S,2)+constant for K in Ks]
        t+=power_kernel(m,Ke,vals,lag)
    Z=[J*(-18)+L*18+constant,J*(-45)+L*45+constant,J*(-36)+L*18+constant,J*(-90)+L*45+constant]
    return t+zero_kernel(m,Z,lag)

def main():
 out={}
 for m in [F('2.974'),F('2.9078145815721927')]:
    data={}
    for R in [3,4]:
        rows=[]
        for lag in [1,2,3,4]:
            j=full(m,R,lag,1,0); l=full(m,R,lag,0,1); e=full(m,R,lag,0,0,F(-1,2))
            mix=full(m,R,lag,1,1)-j-l
            emix=full(m,R,lag,1,0,F(-1,2))-j-e
            assert l.l<=0<=l.n and e.l<=0<=e.n
            rows.append((j,mix,emix))
        dets=[]
        for j in range(4):
            for k in range(j+1,4):
                det=rows[j][0]*rows[k][1]-rows[k][0]*rows[j][1]
                dets.append({"pair":[j+1,k+1],"det":det.json(),"strict_rank":det.l>0 or det.n<0})
        assert dets[0]['strict_rank']
        def d3(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
        def abslo(v):return F(0) if v.l<=0<=v.n else min(abs(v.l),abs(v.n))
        def abshi(v):return max(abs(v.l),abs(v.n))
        def sqrt_floor(x,scale=10**18):
            return F(isqrt((x.numerator*scale*scale)//x.denominator),scale)
        d3s=[d3(*(rows[k]for k in inds)) for inds in combinations(range(4),3)]
        d2s=[rows[i][1]*rows[j][2]-rows[j][1]*rows[i][2]for i,j in combinations(range(4),2)]
        num=sum(abslo(v)**2 for v in d3s)
        den=sum(abshi(v)**2 for v in d2s)
        res3lower=sqrt_floor(num/den) if den else F(0)
        dJL=[rows[i][0]*rows[j][1]-rows[j][0]*rows[i][1]for i,j in combinations(range(4),2)]
        res2lower=sqrt_floor(sum(abslo(v)**2 for v in dJL)/sum(abshi(row[1])**2 for row in rows))
        if R==4:assert res3lower>0
        data[str(R)]={"lags":[{"lag":i+1,"JJ":x.json(),"Jlambda":y.json(),"Jepsilon":z.json()}for i,(x,y,z) in enumerate(rows)],"determinants":dets,"rank3_determinants":[v.json()for v in d3s],"residual_bound_lambda_only":str(res2lower),"residual_bound_two_gradient_adjustments":str(res3lower)}
        print(m,R,'h,2h det',dets[0]['det']['decimal'],'rank3 h,2h,3h',float(d3s[0].l),float(d3s[0].n),'res2',float(res2lower),'res3',float(res3lower))
    out[str(m)]=data
 Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
