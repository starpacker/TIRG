"""Exact Gaussian Wick shell Stein moment bound for ν3 and active ξ bracket."""
from fractions import Fraction as Fr
import sys,json,itertools,math
from collections import defaultdict,Counter
from pathlib import Path
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent/'centered_movie_pair'))
from paired_movie import fh,hd
# exact source rational coefficients
ks=[tuple(x)for x in fh.vectors];idx={k:i for i,k in enumerate(ks)};N=len(ks);z=(0,0,0)
q={k:Fr('2.974')+9*sum(x*x for x in k)for k in ks};v={k:1/q[k]for k in ks}
def neg(x):return tuple(-i for i in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def root(x,n):
    U=10**30;a=-((-x*U**n)//1);lo=0;hi=1
    while hi**n<a:hi*=2
    while hi-lo>1:
        m=(hi+lo)//2
        if m**n>=a:hi=m
        else:lo=m
    return Fr(hi,U)
def exlo(x,N=180):return sum(x**j/Fr(math.factorial(j))for j in range(N+1))
def exup(x,N=150):
    s=exlo(x,N);r=x**(N+1)/Fr(math.factorial(N+1));return s+r/(1-x/Fr(N+2))
def shell(k):
    c=defaultdict(Fr)
    def add(W,coef):
        c[tuple(sorted(W))]+=coef/2
        c[tuple(sorted(map(neg,W)))]+=coef/2
    def prod(W,coef):
        # multiply Wick derivative by Y_-k; actual real scalar, add both conjugates
        add((neg(k),*W),coef)
        for j,t in enumerate(W):
            if t==k:add(W[:j]+W[j+1:],coef*v[k])
    ak=(Fr(str(hd.e1))+Fr(str(fh.P(k,(k,)))))/2
    prod((k,),2*ak)
    for i in ks:
        j=sub(k,i)
        if j in idx:
            cc=Fr(str(hd.g(k,i,j)))+Fr(str(fh.P(k,(i,j))))
            prod((i,j),cc)
    for i in ks:
        for j in ks:
            l=sub(sub(k,i),j)
            if l in idx:prod((i,j,l),-Fr(1,6))
    var=Fr(0);mass={}
    for W,t in c.items():
        if not W:continue
        f=t*t*math.prod(math.factorial(a)for a in Counter(W).values())*math.prod(v[k]for k in W)
        var+=f;mass[len(W)]=mass.get(len(W),Fr(0))+f
    # radial stabilization contribution ||∇phi|| under normalized ν3 rho L2.
    # Original centered gamma s^2=X0²/40+||Xperp||², R=3.5.
    t=Fr('5.75');b=Fr('.824');a={i:Fr(1,40)if i==z else Fr(1)for i in ks}
    M=exup(t*b*b/40/(1-t/(20*q[z])))*root(1/math.prod(1-2*t*a[i]/q[i]for i in ks),2)
    Z=Fr('1.156698114261');sig=root(Z-1,2);R=Fr('3.5')
    radial=Fr('10.25')*R*R*root(Z*M/exlo(t*R*R),4)
    radialcross=radial*root(v[k]*(1+sig),2)
    mean=c.get((),Fr(0));err=sig*root(var,2)+radialcross
    slo=v[k]*(1+mean-err);shi=v[k]*(1+mean+err)
    delta=root(Fr('.000122430')/(Fr('.996')+Fr('.610')*9*sum(x*x for x in k)),2)
    # outward lower sqrt 
    U=10**30
    f=math.isqrt((slo*U*U)//1);lowroot=Fr(f,U)
    actual_lo=max(Fr(0),lowroot-delta)**2;actual_hi=(root(shi,2)+delta)**2
    return dict(k=k,q=str(q[k]),gaussian_cross_mean=str(mean),cross_variance=str(var),variance_rank={str(d):str(x)for d,x in mass.items()},radial_grad_upper=float(radial),nu3_S=[float(slo),float(shi)],actual_S=[float(actual_lo),float(actual_hi)],exact_actual_S=[str(actual_lo),str(actual_hi)])
rows=[shell(k)for k in [(1,0,0),(1,1,0),(1,2,0)]]
x=json.load(open(here0/'active_baseline_xi.json'));s0=[Fr(a)for a in x['actual_S0']];s1=list(map(Fr,rows[0]['exact_actual_S']))
rl=s0[0]/s1[1];ru=s0[1]/s1[0]
# rational pi enclosure
PIlo=Fr('3.141592653589793238462643383279');PIhi=Fr('3.141592653589793238462643383280')
U=10**30
rlr=Fr(math.isqrt(((rl-1)*U**2)//1),U)
lo=rlr/(2*PIhi);hi=root(ru-1,2)/(2*PIlo)
out=dict(scope='actual original active stationary shell second moments via exact Gaussian Wick Stein identity of ν3 and anisotropic Talagrand; independent static xi/L only, no slope',rows=rows,S0=x['actual_S0'],ratio=[float(rl),float(ru)],xi_over_L=[float(lo),float(hi)],xi_exact=[str(lo),str(hi)])
(here0/'active_shell_bound.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
