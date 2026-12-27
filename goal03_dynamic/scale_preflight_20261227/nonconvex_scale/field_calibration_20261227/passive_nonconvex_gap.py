"""Explicit passive spectral gap by bounded local convexification, no samples.
R4 qualified passive r0, and R5 provisional bracket only as feasibility.
"""
from passive_iid_static_certificate import F,lower_exp,upper_exp,up_sqrt
from field_static_preflight import modes
import json
from pathlib import Path
here=Path(__file__).resolve().parent
def certificate(R,r,m,density,lam):
    R=int(R);u=F(R,3);r,m,C,lam=map(lambda x:F(str(x)),[r,m,density,lam]);assert lam>max(0,r)
    a2=6*(lam-r)/u;osc=F(3,2)*(lam-r)**2/u
    gap=lam/upper_exp(osc); # conservative exact fractional lower
    keys,K=modes(R);idx={tuple(k):i for i,k in enumerate(keys)};V=[1/(F(int(k))+m)for k in K]
    mean=sum(F(int(k))*v for k,v in zip(K,V));mom=mean**2;count=0
    for i,p in enumerate(keys):
        for j,q in enumerate(keys):
            k=idx.get(tuple(p+q))
            if k is None:continue
            c=F(int(K[i]+K[j]-K[k]),2);mom+=2*c*c*V[i]*V[j];count+=1
    # independently price Gaussian density ratio via Jensen. No observed acceptance used.
    v=sum(V);D=(m-r)*v/2-u*v*v/8;E=F(3,2)*max(m-r,F(0))**2/u
    assert upper_exp(E-D)<C
    bs=up_sqrt(C*mom);rows=[]
    for T in [6,12,18,24,30,36,40,48]:
        # convenient outward rational rounding of both gap and norm before power series
        G=F(int(gap*10**8),10**8);B=F(int(bs*10**6)+1,10**6)
        eta=1/(G*lower_exp(G*T));rows.append(dict(T=T,gap_lower=str(G),b_norm_upper=str(B),g_tail_upper=str(B*eta),H_tail_upper=str(eta),g_tail_display=float(B*eta),H_tail_display=float(eta)))
    return dict(R=R,r=str(r),m=str(m),u=str(u),density_ratio_upper=str(C),lambda_convex=str(lam),a_squared=str(a2),oscillation=str(osc),spectral_gap_lower=str(gap),spectral_gap_display=float(gap),b_L2_upper=str(bs),b_L2_display=float(bs),ordered_triads=count,rows=rows)
if __name__=='__main__':
    r=certificate(4,'-.170406427386246','1.2',21,'.58')
    (here/'R4_passive_nonconvex_gap.json').write_text(json.dumps(r,indent=2)+'\n')
    print(r['spectral_gap_display'],r['b_L2_display'],[(x['T'],x['g_tail_display'],x['H_tail_display'])for x in r['rows']])
