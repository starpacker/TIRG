"""Momentum-resolved Wick contraction Schur screen for C grad (-Lgamma)^-1 r.
Reference upper algebra, numeric residual norms only."""
from physical_quartic_batch_tangent import *
from math import factorial,comb,sqrt
from collections import defaultdict
from itertools import product
def run20():
    m=1.75;qq=K+m;v=1/qq;cL=m-1-v.sum()/2;keys=list(map(tuple,M.keys));p=[{(0,0,0):1.}]
    for n in range(3):
        Z=defaultdict(float)
        for a,x in p[-1].items():
            for k,y in zip(keys,v):Z[tuple(i+j for i,j in zip(a,k))]+=x*y
        p.append(Z)
    # H_{r-k}(-S) sum over contracted p's and derivative i with i=-S-sum(p).
    H={}
    for r in [1,3]:
        for k in range(r+1):
            values={}
            for S,w in p[r-k].items():
                G=sum(qq[i]*p[k].get(tuple(a-b for a,b in zip(S,key)),0.)for i,key in enumerate(keys))
                values[S]=w*G
            H[r,k]=max(values.values())
    z=json.loads((here/'hodge_scalar_top_exact.json').read_text());fit=json.loads((here/'hodge_scalar_dual_fit_300.json').read_text())
    # exact-in-algebra norm of chi lower by rank from stored lower residual
    norms=defaultdict(float)
    for line in (here/'hodge_scalar_lower_residual_300.dat').read_text().splitlines():
        a=line.split();r,m=int(a[0]),int(a[1]);c=float(a[2]);w=list(map(int,a[3:]));from collections import Counter
        wt=np.prod(v[w])*__import__('math').prod(factorial(n)for n in Counter(w).values())/m
        norms[r]+=wt*c*c/sum(qq[k]for k in w)**2
    norms[7]=z['Hminus2']**2
    rows=[];byout=defaultdict(float)
    for n,v2 in sorted(norms.items()):
        for r,c in [(1,cL),(3,-1/6)]:
            for k in range(min(n-1,r)+1):
                d=n-1+r-2*k
                f=n*abs(c)*factorial(k)*comb(n-1,k)*comb(r,k)*sqrt(factorial(d)/factorial(n)*H[r,k])
                val=f*sqrt(v2);byout[d]+=val
                rows.append(dict(n=n,r=r,contractions=k,output_rank=d,momentum_hist_factor=H[r,k],operator_upper=f,contribution=val))
    total=sqrt(sum(x*x for x in byout.values()))
    out=dict(scope='momentum-convolution Schur Cauchy upper algebra, floating screen only',norms={k:sqrt(x)for k,x in norms.items()},rows=rows,output_rank_upper=dict(byout),gaussian_Cgrad_upper_candidate=total,physical_comparison_candidate=sqrt(3.116814)*total)
    (here/'hodge_C_operator_schur_screen.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k!='rows'},flush=True)
if __name__=='__main__':run20()
