"""Deterministic two-scale Poincare bound for nonconvex zero mode.
Only the passive Gibbs model, using exact conditional BL / Cramer-Rao and Fourier counts.
No physical samples. Exact rationals, positive rounded gap lower.
"""
from field_static_preflight import modes
from fractions import Fraction as F
from collections import Counter
import json
from pathlib import Path
here=Path(__file__).resolve().parent
def run(R,r,v0):
 r=F(str(r));u=F(R,3);a=u/2;v0=F(str(v0));keys,K=modes(R);keys=[tuple(map(int,k))for k,v in zip(keys,K)if v>0];K=[9*sum(x*x for x in k)for k in keys];shell=Counter(K);Kmap=dict(zip(keys,K))
 V={q:1/(F(q)+r)for q in shell};assert all(v>0 for v in V.values())
 cnt=Counter()
 for p,kp in zip(keys,K):
    for k,kk in zip(keys,K):
       q=(k[0]-p[0],k[1]-p[1],k[2]-p[2]);kq=Kmap.get(q)
       if kq is not None:cnt[kk,kp,kq]+=1
 # conditional variance U_z bound C+Q z^2
 C=u*u*sum(F(n)*V[x]*V[y]*V[z]for (x,y,z),n in cnt.items())
 Q=u*u*sum(F(n)*V[k]**2 for k,n in shell.items())
 sv=lambda v:sum(F(n)/(F(k)+r+a*v)for k,n in shell.items())
 assert sv(v0)>=v0
 L=a*sum(F(n)/(F(k)+r+a*v0)**2 for k,n in shell.items())
 lam0=r+a*v0-C;lam2=a/(1+L)-Q;assert lam0>0 and lam2>0
 maxratio=max(C/lam0,Q/lam2);ly=min(shell)+r
 upper=1/lam0+(1+maxratio)/ly;gap=1/upper
 out=dict(scope='strict passive two-scale Dirichlet/variance comparison, no sampling',R=R,r=str(r),u=str(u),v0=str(v0),s_v0=str(sv(v0)),L=str(L),C=str(C),Q=str(Q),conditional_marginal_curvature_constant=str(lam0),conditional_marginal_curvature_z2=str(lam2),high_gap=str(ly),ratio_upper=str(maxratio),full_gap_lower=str(gap),n_momentum_triples=sum(cnt.values()),rounded_gap_lower=float(F(int(gap*10**8),10**8)),display=dict(v0=float(v0),s_v0=float(sv(v0)),C=float(C),Q=float(Q),L=float(L),lam0=float(lam0),lam2=float(lam2),maxratio=float(maxratio),high_gap=float(ly),full_gap_lower=float(gap)))
 return out
if __name__=='__main__':
 for R,r,v0 in [(4,'-.170406427386246','4.15'),(5,'-1.9555710196119773','5.55')]:
    d=run(R,r,v0);(here/f'R{R}_passive_two_scale_gap.json').write_text(json.dumps(d,indent=2)+'\n');print(R,d['display'],flush=True)
