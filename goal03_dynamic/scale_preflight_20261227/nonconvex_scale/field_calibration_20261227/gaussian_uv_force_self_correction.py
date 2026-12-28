"""Exact linear Wick component of D(A_G^-1 beta_k) beta, same OU reference only."""
from gaussian_uv_force_homogenization import K,m
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import json,math
def calc(R,k):
    shell=Counter();kn=K(k)
    for q in product(range(-R,R+1),repeat=3):
        a=K(q)
        if a>9*R*R:continue
        p=tuple(x-y for x,y in zip(k,q));b=K(p)
        if b>9*R*R:continue
        d=9*sum(x*y for x,y in zip(q,k));c=a-d
        if c and d:shell[(a,b)]+=c*d
    g2=F(3,2500*R);value=4*g2*sum(F(c)/((a+b+2*m)*(a+m)) for (a,b),c in shell.items())
    # check alternative symmetric formula via p<->q (same exact integer charge).
    paired=F(0)
    for (a,b) in {tuple(sorted(t)) for t in shell}:
        # c=(a+b-K(k))/2 is symmetric; d=(a+K(k)-b)/2.
        c=F(a+b-kn,2)
        if not c:continue
        na=F(shell.get((a,b),0))/(c*F(a+kn-b,2)) if a+kn!=b else None
        nb=F(shell.get((b,a),0))/(c*F(b+kn-a,2)) if b+kn!=a else None
        n=na if na is not None else nb
        if n is None:continue
        if na is not None and nb is not None:assert na==nb
        z=n*c*(F(a+kn-b,2)/(a+m)+F(b+kn-a,2)/(b+m))/(a+b+2*m)
        paired+=z/2 if a==b else z
    assert value==4*g2*paired
    target=math.pi/625*(kn/9)
    return dict(R=R,k=k,linear_active_self_correction=float(value),asymptotic=target,ratio=float(value)/target if target else 0,shell_groups=len(shell),exact=str(value) if R<=8 else None)
def main():
    rows=[]
    for R in (3,4,5,8,12,16,24,32,48):
      for k in ((0,0,0),(1,0,0),(1,1,0),(1,2,0)):
        row=calc(R,k);rows.append(row);print({k:row[k] for k in ('R','k','linear_active_self_correction','ratio')},flush=True)
      Path('GAUSSIAN_UV_FORCE_SELF_CORRECTION.json').write_text(json.dumps(dict(scope='exact Gaussian Wick linear term of D(A_G^-1 beta_k) beta, not true active effective diffusion',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
