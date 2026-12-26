"""Localized true-law score ball using exact stationary weighted test and Gaussian tail moments."""
from fractions import Fraction as F
from math import factorial
from itertools import product
import json
from pathlib import Path
here=Path(__file__).resolve().parent
U=10**45
def ceil(x):return -(-x.numerator//x.denominator)
def root(x,n):
    if not x:return F()
    a=ceil(x*U**n);lo=0;hi=1
    while hi**n<a:hi*=2
    while hi-lo>1:
        m=(hi+lo)//2
        if m**n>=a:hi=m
        else:lo=m
    return F(hi,U)
def exp_upper(x,N=180):
    s=sum(x**k/F(factorial(k))for k in range(N+1))
    first=x**(N+1)/factorial(N+1)
    assert x<N+2
    return s+first/(1-x/F(N+2))
def exp_lower(x,N=240):return sum(x**k/F(factorial(k))for k in range(N+1))
def hpoly(rank,p):
    z=root(F(p-1),2);return sum(root(x,2)*z**d for d,x in enumerate(rank))
K=[9*sum(z*z for z in k)for k in product(range(-3,4),repeat=3)if sum(z*z for z in k)<=9]
m=F('2.974');b=F('.824');q=[m+k for k in K];Z=1+F('.4251917227372341')**2
P=json.loads(Path('/tmp/tirg-scale-preflight-20261227/visible_stein_third/potential_mass.json').read_text())
P=[F(0)]+[F(P['rank'][str(d)]['all'])+F(1,10**18) for d in range(1,6)]
form=json.loads(Path('/tmp/tirg-scale-preflight-20261227/mass_score_response/form_moments.json').read_text())
FF=[F(x)+F(1,10**21)for x in form['form']['rank']]
ranks=json.loads(Path('/tmp/tirg-certificate-20261226/euclid_combined_residual.json').read_text())['energy']
R=[F(x)+F(1,10**18)for x in ranks];R[6]=F('0.000001503437330939')
p16=hpoly(P,16);f16=hpoly(FF,16);r8=hpoly(R,8)
# arbitrary additive constant of formal potential selected Gaussian centered P, log r.
t=F('5.75');a=[F(1,40)if k==0 else F(1)for k in K]
den=[1-2*t*ai/qi for ai,qi in zip(a,q)];assert min(den)>0
mgf=exp_upper(t*b*b/40/(1-t/(20*m)))*root(1/F(__import__('functools').reduce(lambda x,y:x*y,den,F(1))),2)
# log r term for r>=1: r*log(r)^2 <=16 r^(5/4) (sup log^2 / r^1/4 = (8/e)^2<16);
# r<=1 r log^2 <=1; r^2 norm Z. Holder exponents 5/8,1/8,1/4.
rows=[]
for R0 in [3.5,4.,4.5,5.,5.5,6.,6.5,7.,7.5,8.]:
    R0=F(str(R0));w=F(1,2)
    E=min(F(1),mgf/exp_lower(t*R0*R0))
    E8=root(E,8);E16=root(E,16)
    Rt=root(Z,4)*r8*E8
    logtail=4*root(Z**5,16)*E8+E8**3*E16 # E^(7/16)
    poly= root(Z,4)*p16*E8
    Bt=2/w*(1+f16)*(logtail+poly)
    Ct=2/w*(logtail+poly)
    # A² <= (Rt+Bt) A + Rt Ct. Exact positive quadratic root.
    A=(Rt+Bt+root((Rt+Bt)**2+4*Rt*Ct,2))/2
    err=A+Rt/2
    rows.append(dict(cut_start=float(R0),cut_end=float(R0+w),gamma_tail=float(E),R0_tail=float(Rt),log_ratio_times_form_tail=float(Bt),score_tail=float(A),centered_score_error_tail=float(err),exact_error_tail=str(err)))
out=dict(scope='conditional strict actual stationary score-tail inequality via stationary weak equation, exact rational Gaussian hypercontractivity/Markov arithmetic; ordinary assumptions from prior μ score/radius; no camera KL',rank_P=[str(x)for x in P],rank_F=[str(x)for x in FF],rank_R0=[str(x)for x in R],P_L16=float(p16),F_L16=float(f16),R0_L8=float(r8),gamma_mgf_upper=float(mgf),rows=rows)
(here/'local_score_tail.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
