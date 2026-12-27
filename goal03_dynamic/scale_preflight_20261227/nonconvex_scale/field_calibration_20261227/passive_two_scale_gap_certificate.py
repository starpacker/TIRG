"""Exact rational two-scale passive Gibbs gap for frozen 3D r,u.
No simulated trajectories or quadrature. All positivity and interval arithmetic rational."""
from fractions import Fraction as F
from collections import Counter
from math import isqrt
import json
from pathlib import Path
from static_drift_moment_diagnostic import PARAM,FieldStrang,H
HERE=Path(__file__).parent

def ceil_grid(x,k=10**12):
    return F(-((-x.numerator*k)//x.denominator),k)
def floor_grid(x,k=10**12):
    return F((x.numerator*k)//x.denominator,k)
def root_lower(counts,r,u,t,steps=35):
    # unique v*=Σ n/(K+r+u(t+v)/2), D=1
    lo=F(0);hi=sum(F(n)/(K+r)for K,n in counts.items())
    for _ in range(steps):
        m=(lo+hi)/2
        val=sum(F(n)/(K+r+u*(t+m)/2)for K,n in counts.items())-m
        if val>=0:lo=m
        else:hi=m
    return floor_grid(lo),ceil_grid(hi)
def spec_upper(a,b,eta):
    # matrix [[a,sqrt(a b)],[sqrt(a b),b+1/eta]]; exact rational eigenvalue enclosure
    cc=b+1/eta;lo=max(a,cc);hi=a+cc
    for _ in range(34):
        t=(lo+hi)/2
        if t>=a and t>=cc and (t-a)*(t-cc)>=a*b:hi=t
        else:lo=t
    return ceil_grid(hi)
def fs(x):return str(x)
def main(R):
    r=F(str(PARAM[R][0]));u=F(R,3);M=FieldStrang(R,PARAM[R][0],0.,H).model
    ks=[tuple(int(v)for v in k)for k,K in zip(M.keys,M.K)if K>0]
    kd={k:9*sum(v*v for v in k)for k in ks};counts=Counter(kd.values());eta=min(counts)+r
    tri=Counter()
    for k in ks:
        K=kd[k]
        for q in ks:
            d=tuple(a-b for a,b in zip(k,q))
            if d in kd:tri[tuple(sorted((K,kd[q],kd[d])))]+=1
    S2=sum(F(n)/(K+r)**2 for K,n in counts.items())
    C3=sum(F(n)/((K+r)*(J+r)*(L+r))for (K,J,L),n in tri.items())
    B0=u*u*C3;B1=u*u*S2;A=u/2-B1
    v0,hi=root_lower(counts,r,u,F(0))
    C0=r-B0+u*v0/2;b=u*S2/2;d=b/(1+b);slope=A-u*d/2
    assert eta>0 and C0>0 and slope>0 and A>0
    # F(t)=r−B0+A t+u v*(t)/2 monotone from derivative ≥slope; grid lower
    # for each interval use lower F(left), upper B(right); tail direct linear lower.
    records=[];max_lam=F(0);max_ratio=F(0)
    step=F(1,2);end=F(128);n=int(end/step)
    for i in range(n):
        t=step*i;v,_=root_lower(counts,r,u,t);fl=r-B0+A*t+u*v/2
        assert fl>0
        br=B0+B1*(t+step);ratio=br/fl
        lam=spec_upper(1/fl,ratio/eta,eta)
        if lam>max_lam:max_lam=lam
        if ratio>max_ratio:max_ratio=ratio
        records.append([float(t),float(v),float(fl),float(lam)])
    fl=r-B0+A*end;assert fl>0
    ratio=max((B0+B1*end)/fl,B1/A);lam=spec_upper(1/fl,ratio/eta,eta)
    max_lam=max(max_lam,lam);max_ratio=max(max_ratio,ratio);gap=floor_grid(1/max_lam)
    assert gap>0
    # simple piecewise affine proof independent of grid
    t0=v0/d;ratio2=max(B0/C0,(B0+B1*t0)/(C0+slope*t0),B1/A)
    simple=floor_grid(1/spec_upper(1/C0,ratio2/eta,eta))
    physical=floor_grid(gap/(F(R,3)**2))
    out=dict(R=R,scope='exact rational arithmetic and analytic conditional BL/CR/two-scale Poincare; true even passive density with calibrated r,u, any constant H; not actual active gap',
        exact=dict(r=fs(r),u=fs(u),eta=fs(eta),S2=fs(S2),C3=fs(C3),v0_lower=fs(v0),v0_upper=fs(hi),marginal_curvature_lower=fs(C0),positive_curvature_slope=fs(slope),cross_B0=fs(B0),cross_B1=fs(B1),max_eigenvalue_upper=fs(max_lam),gap_lower=fs(gap),physical_gap_lower=fs(physical),simple_gap_lower=fs(simple)),
        numeric=dict(v0=float(v0),marginal_curvature_lower=float(C0),curvature_slope=float(slope),gap=float(gap),physical_gap=float(physical),simple_gap=float(simple),max_B_over_F=float(max_ratio)),grid=records,tail=dict(t=float(end),F_lower=float(fl),lambda_upper=float(lam)))
    (HERE/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').write_text(json.dumps(out,indent=2)+'\n')
    print(R,out['numeric'],flush=True)
if __name__=='__main__':
    for R in (3,4,5):main(R)
