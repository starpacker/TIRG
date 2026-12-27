"""L² movie signed weak score history bound at convex R3 passive law.
Conditional on density/path weak differentiability. No physical samples.
"""
from R3_weak_horizon_bound import F,r,D,C,variance,mu,up_sqrt,down_sqrt,lower_exp
from pathlib import Path
import json
def row(c):
    G2=variance+(mu+c)**2;v2=up_sqrt(C*G2);v4=3*up_sqrt(up_sqrt(C)*G2)
    h2=v2/down_sqrt(r);h4=up_sqrt(h2*h2+4*v4*v4/r);k2=v4*h4/down_sqrt(r)
    results=[]
    for T in map(F,[6,12,18,24,30]):
        E=1/lower_exp(r*T,100)
        e1=2*E*h2
        e2=2*E*(k2+up_sqrt(F(3))*v4*h4*(up_sqrt(r)*T+up_sqrt(2*T/F('2.718')))+3*h4*v4*up_sqrt(D/2))
        Q=10**24
        upper=lambda x:F(-(-x.numerator*Q//x.denominator),Q)
        results.append(dict(T=float(T),signed_L2_first_upper=str(upper(e1)),signed_L2_second_upper=str(upper(e2)),display=[float(upper(e1)),float(upper(e2))]))
    return dict(c=str(c),rows=results)
def main():
    out=dict(scope='conditional stationary versus equal passive-initialized history signed movie density coefficients, full L2(p0) not just fixed bounded witness; no step/stat uncertainty or physics acquisition',rows=[row(F(c))for c in ['0','-112.1878938557258','-120','-105']])
    Path('R3_movie_L2_history_bound.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()
