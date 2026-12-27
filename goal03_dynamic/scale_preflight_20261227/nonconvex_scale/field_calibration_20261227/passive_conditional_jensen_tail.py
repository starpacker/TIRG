"""Uniform-mode conditional Jensen density bound and centered static response tail.
R4 qualified and R5 frozen candidate; no samples. Exact rational quadrature and Gaussian moments.
"""
from passive_iid_static_certificate import F,lower_exp,upper_exp,up_sqrt,down_sqrt
from field_static_preflight import modes
from collections import Counter
from pathlib import Path
import json
here=Path(__file__).resolve().parent
Q=10**28
def lo(x):return F(int(x*Q),Q)
def hi(x):return F(int(x*Q)+1,Q)
def exp_lo(x):return lower_exp(x,80)if x>=0 else 1/upper_exp(-x,80)
def bound(R,r,m,gap):
    r,m,G=map(lambda x:F(str(x)),[r,m,gap]);u=F(R,3);keys,K=modes(R);allK=list(map(int,K));Vy=sum(1/(F(k)+m)for k in allK if k>0);A=r/2+u*Vy/4;J=(m-r)*Vy/2-u*Vy*Vy/8;E=F(3,2)*(m-r)**2/u
    assert A>0
    integral=sum(lo(exp_lo(-A*x*x-u*x**4/24))for x in [F(i,128)for i in range(1,513)])/128
    nlo=down_sqrt(2*m/F('3.1415926535897932384627'))*exp_lo(J)*integral
    C=hi(upper_exp(E,80)/nlo)
    V=[1/(F(k)+m)for k in allK];c=sum(F(k)*v for k,v in zip(allK,V));center=F(str(float(c)))
    idx={tuple(k):i for i,k in enumerate(keys)};counts=Counter()
    for i,p in enumerate(keys):
       for j,q in enumerate(keys):
          k=idx.get(tuple(p+q))
          if k is None:continue
          counts[allK[i],allK[j],allK[k]]+=1
    centered2=(c-center)**2+sum(F(n)*F(2)*F(kp+kq-kk,2)**2/(F(kp)+m)/(F(kq)+m)for (kp,kq,kk),n in counts.items())
    B=up_sqrt(C*centered2);rows=[]
    for T in [12,18,24,30]:
        times=[F(T)+F('.016')*i for i in range(376)]
        D=sum(hi(1/(G*lower_exp(G*t,80)))for t in times)/len(times)
        rows.append(dict(window=[T,T+6],g_tail_upper=str(hi(B*D)),H_tail_upper=str(hi(D)),g_tail_display=float(B*D),H_tail_display=float(D)))
    return dict(scope='rigorous fixed passive ideal law conditional Jensen upper density and centered response analytical tail',R=R,r=str(r),m=str(m),gap_lower=str(G),conditional_Vy=str(Vy),integrand_A=str(A),log_prefactor=str(J),integral_lower=str(integral),density_upper=str(C),density_display=float(C),center=str(center),center_display=float(center),centered_source_L2_upper=str(B),centered_source_L2_display=float(B),n_ordered_triads=sum(counts.values()),rows=rows)
if __name__=='__main__':
    for R,r,m,gap in [(4,'-.170406427386246','1.2','1.36869680'),(5,'-1.9555710196119773','.5','.49364072')]:
        d=bound(R,r,m,gap);(here/f'R{R}_passive_conditional_jensen_tail.json').write_text(json.dumps(d,indent=2)+'\n');print(R,d['density_display'],d['center_display'],d['centered_source_L2_display'],[(x['window'],x['g_tail_display'])for x in d['rows']],flush=True)
