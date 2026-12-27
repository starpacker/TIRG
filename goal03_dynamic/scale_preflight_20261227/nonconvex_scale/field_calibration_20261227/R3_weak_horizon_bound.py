"""Conditional analytic continuous-time weak witness horizon bound, no samples.
Assumes stationary second density derivatives are identified by weak Poisson
equations and appropriate differentiability of path/movie expectation.
"""
from fractions import Fraction as F
from passive_iid_static_certificate import up_sqrt,down_sqrt,lower_exp,upper_exp
from field_static_preflight import modes
from collections import Counter
import json
from pathlib import Path
R=3;r=F('1.3109702761792865');u=F(1);D=F('.016')
keys,K0=modes(R);K=list(map(int,K0));V={k:1/(k+r)for k in set(K)}
m=dict(zip(map(tuple,keys),K));counts=Counter()
for p,kp in m.items():
    for q,kq in m.items():
        kk=m.get(tuple(a+b for a,b in zip(p,q)))
        if kk is not None:counts[kp,kq,kk]+=1
variance=sum(F(2*n)*F(kp+kq-kk,2)**2*V[kp]*V[kq]for (kp,kq,kk),n in counts.items())
mu=sum(k*V[k] for k in K)
C=upper_exp(u*sum(V[k]for k in K)**2/8,80)
def bounds(c):
    G2=variance+(mu+c)**2
    v2=up_sqrt(C*G2)
    v4=3*up_sqrt(up_sqrt(C)*G2)
    h2=v2/down_sqrt(r)
    h4=up_sqrt(h2*h2+4*v4*v4/r)
    k2=v4*h4/down_sqrt(r)
    rows=[]
    for T in map(F,[6,12,18,24,30]):
        exp=1/lower_exp(r*T,100)
        a=exp*(k2+up_sqrt(F(3))*v4*h4*(up_sqrt(r)*T+up_sqrt(2*T/F('2.718')))+h2*up_sqrt(D/2)*v2)
        first=exp*h2
        rows.append(dict(T=float(T),first_upper=float(first),second_upper=float(a),first_exact=str(first),second_exact=str(a)))
    return dict(c=str(c),gaussian_norm2=float(G2),v2_upper=float(v2),v4_upper=float(v4),h2_upper=float(h2),h4_upper=float(h4),k2_upper=float(k2),rows=rows)
def main():
    rows=[bounds(c)for c in map(F,['0','-112.1878938557258','-120','-105'])]
    out=dict(scope='conditional continuous weak density differentiability; rigorous analytical passive-start horizon bounds for any bounded five-frame witness, not step/statistic error, no acquisition',r=str(r),n_modes=len(K),n_ordered_pairs=sum(counts.values()),gaussian_b_mean=float(mu),gaussian_b_variance_trace=float(variance),gibbs_density_ratio_upper=float(C),rows=rows)
    Path('R3_weak_horizon_bound.json').write_text(json.dumps(out,indent=2)+'\n')
    d=json.loads(json.dumps(out));Q=10**24
    for row in d['rows']:
        for z in row['rows']:
            for k in ['first','second']:
                exact=F(z.pop(k+'_exact'));n=-(-exact.numerator*Q//exact.denominator)
                z[k+'_rounded_upper_rational']=str(F(n,Q))
                assert F(n,Q)>=exact
    Path('R3_weak_horizon_bound_compact.json').write_text(json.dumps(d,indent=2)+'\n')
    print({k:v for k,v in out.items()if k!='rows'})
    for q in rows:print(q['c'],[(z['T'],z['first_upper'],z['second_upper'])for z in q['rows']])
if __name__=='__main__':main()
