"""Poincare-only signed movie L² history bound on qualified nonconvex anchors.
Conditional on stationary/path derivative regularity. No physical samples.
No log-Sobolev/hypercontractivity is asserted for nonconvex Gibbs.
"""
from passive_iid_static_certificate import F,up_sqrt,down_sqrt,lower_exp
from field_static_preflight import modes
from collections import Counter
from pathlib import Path
import json
def run(R,c):
    jf='R4_passive_' if R==4 else 'R5_new_passive_'
    D=json.loads(Path(jf+'conditional_jensen_tail.json').read_text());G=json.loads(Path(jf+'two_scale_matrix_gap.json').read_text())
    lam=F(G['gap_lower']);m=F(D['m']);C=F(D['density_upper']);c=F(str(c));keys,K0=modes(R);K=list(map(int,K0));V={k:1/(k+m)for k in set(K)}
    kmap=dict(zip(map(tuple,keys),K));cnt=Counter()
    for p,kp in kmap.items():
        for q,kq in kmap.items():
            kk=kmap.get(tuple(a+b for a,b in zip(p,q)))
            if kk is not None:cnt[kp,kq,kk]+=1
    G2=2*sum(F(n)*F(kp+kq-kk,2)**2*V[kp]*V[kq]for (kp,kq,kk),n in cnt.items())+(sum(k*V[k]for k in K)+c)**2
    v2=up_sqrt(C*G2);v4=3*up_sqrt(up_sqrt(C)*G2);h2=v2/down_sqrt(lam);h4=up_sqrt(h2*h2+4*v4*v4/lam);k2=v4*h4/down_sqrt(lam);M4=up_sqrt(up_sqrt(h4**4+3*h2**4))
    d=F('.016');const=4/down_sqrt(lam)+up_sqrt(2*F('3.1415926535897932384627')/(F('2.718')*lam))
    rows=[]
    for T in map(F,[12,18,24,30,36,48,60]):
        e=1/lower_exp(lam*T,160);e4=1/lower_exp(3*lam*T/4,160)
        A=2*e*h2;B=2*(e*k2+e4*v4*M4*(const+up_sqrt(3*d/2)))
        Q=10**24
        up=lambda x:F(-(-x.numerator*Q//x.denominator),Q)
        rows.append(dict(T=float(T),signed_L2_first_upper=str(up(A)),signed_L2_second_upper=str(up(B)),display=[float(up(A)),float(up(B))]))
    return dict(scope='conditional exact-arithmetic spectral-gap-only stationary signed movie L2 history bound; no step or statistical uncertainty',R=R,r=D['r'],m=D['m'],c=str(c),gap=str(lam),density_cap=str(C),n_ordered_pairs=sum(cnt.values()),rows=rows)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--R',type=int,required=True);p.add_argument('--c',required=True);a=p.parse_args();o=run(a.R,a.c);Path(f'R{a.R}_nonconvex_movie_L2_history_bound.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
