"""Exact algebra of Hartree matching obstruction (approximation, NOT exact physical ξ)."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json
from pathlib import Path
here=Path(__file__).resolve().parent
def sr(x,U=10**24):
    y=isqrt((x*U*U)//1);l=F(y,U);h=l if l*l==x else F(y+1,U);return l,h
def root(K,kap):
    u=kap;g2=F(1,2500)/kap
    def f(m):
        S=sum(F(k)/(F(k)+m)for k in K if k)
        return F(4,9)*m**3/u-g2*S*S
    lo=F(0);hi=F(20)
    assert f(lo)<0<f(hi)
    for i in range(100):
        m=(lo+hi)/2
        if f(m)<0:lo=m
        else:hi=m
    return lo,hi
rows=[]
for R in (3,4,5,6,8,9):
    kap=F(R,3);K=[9*sum(i*i for i in z)for z in product(range(-R,R+1),repeat=3)if sum(i*i for i in z)<=R*R]
    lo,hi=root(K,kap)
    m=F('2.974');b=F('.824')
    S=sum(F(k)/(F(k)+m)for k in K if k)
    gL,gU=sr(F(1,2500)/kap)
    maxL,maxU=sr(F(4,9)*m**3/kap)
    # h' needed to keep b,m fixed under Hartree; actual relation must include central third moment
    hL=m*b-kap*b**3/3-gU*S;hU=m*b-kap*b**3/3-gL*S
    r=m-kap*(b*b+sum(1/(m+k)for k in K))/2
    khL,khU=sr(kap**5)
    # physical h_bare to cancel source at mean zero: -g' S/kap^(5/2)=-.02 S/kap^3 exact
    hb=-F(1,50)*S/kap**3
    rows.append(dict(R=R,kappa=float(kap),N=len(K),m_min_bracket=[float(lo),float(hi)],m_min_exact=[str(lo),str(hi)],desired_m=float(m),max_hartree_cubic_left=[float(maxL),float(maxU)],source_right=[float(gL*S),float(gU*S)],no_Hartree_solution_at_original_proxy=bool(gL*S>maxU),prospective_hprime_for_fixed_b_m=[float(hL),float(hU)],prospective_bare_mass_for_b_m=float(r/kap**2),bare_zero_mean_Hartree_counterterm=float(hb)))
out=dict(scope='exact algebra/rational root bracket in Hartree closure ONLY, no exact physical critical exclusion or authorization to alter protocol',original_proxy_mass_interval=[9/(4.859362281949254-1),9/(3.4038965008539472-1)],rows=rows)
(here/'hartree_obstruction.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
