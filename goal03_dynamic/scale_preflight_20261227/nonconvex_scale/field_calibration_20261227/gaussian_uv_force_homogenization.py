"""Exact rational Gaussian quadratic current moments, not physical samples.
Uses engineering a_n=9|n|²+m and physical drive g_R²=3/(2500R).
"""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import json, math
m=F(6547816333015511,2251799813685248)
def K(p):return 9*sum(x*x for x in p)
def calc(R,k):
    counts=Counter()
    for p in product(range(-R,R+1),repeat=3):
        a=K(p)
        if a>9*R*R:continue
        q=tuple(x-y for x,y in zip(k,p));b=K(q)
        if b>9*R*R:continue
        c=-9*sum(x*y for x,y in zip(p,q))
        if c:counts[(min(a,b),max(a,b),c*c)]+=1
    g2=F(3,2500*R);var=F(0);h1=F(0);h2=F(0)
    for (a,b,c),n in counts.items():
        w=2*g2*n*c/((a+m)*(b+m)); rate=a+b+2*m
        var+=w;h1+=w/rate;h2+=w/(rate*rate)
    return dict(R=R,k=k,ordered_nonzero=sum(counts.values()),shell_groups=len(counts),
      variance=float(var),Hminus1_sq=float(h1),Poisson_L2_sq=float(h2),effective_noise_bracket=2*float(h1),
      rate_ratio=float(h1)/(math.pi/1875),R_times_poisson=float(h2)*R,
      exact_h1=str(h1) if R<=8 else None)
def main():
    rows=[]
    for R in [3,4,5,8,12,16,24,32,48,64]:
        for k in ((0,0,0),(1,0,0),(1,1,0),(1,2,0)):
            row=calc(R,k);rows.append(row);print({k:row[k] for k in ('R','k','Hminus1_sq','effective_noise_bracket','R_times_poisson')},flush=True)
        Path('GAUSSIAN_UV_FORCE_HOMOGENIZATION.json').write_text(json.dumps(dict(scope='exact Gaussian force covariance and Poisson moment calculation, no physical samples or interacting approximation claim',m=str(m),asymptotic_Hminus1_sq=math.pi/1875,asymptotic_noise_bracket=2*math.pi/1875,rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
