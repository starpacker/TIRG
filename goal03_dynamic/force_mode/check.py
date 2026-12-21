"""Direct weighted physical forces by longitudinal splitting and Gaussian momentum contractions."""
from pathlib import Path
import sys,json
dir0=Path(__file__).resolve().parent
sys.path.insert(0,str(dir0.parent/'six_defect'))
from math import ceil,comb,factorial,prod
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter,defaultdict
from weighted import rt
from history import indices,sized
from reverse import diff
from static_mom import mass,grid,delta,up,out

tab=json.loads((dir0.parent/'stein_diss/block.json').read_bytes())
radius={int(p):F(row['root']['upper'])**int(p) for p,row in tab.items()}
energy={int(p):F(row['0']['upper']) for p,row in tab.items()}
zero=(0,0,0)
kp={i:k for i,k in grid.items() if k}
shift=F('1.974')-F('.824')**2/2-sum(1/(mass+j) for j in kp.values())/2
def b2(i,j,K,kind):
    u=((i-K)*(mass+i)+(j-K)*(mass+j))/(50*(3*mass+i+j+K))
    return u if kind=='U' else -F('.412')+F(i+j-K,100)-2*u
@lru_cache(None)
def bins(K,kind):
    H=next(i for i,k in kp.items() if k==K)
    # A,B,C,D = W0, Wperp, G0, Gperp. Only Gperp is Wick ordered.
    # For d=one or more Gaussian legs cache binned kernel squares.
    val=defaultdict(Counter)
    fixed=defaultdict(Counter)
    for n in ([2] if kind=='U' else [1,2,3]):
        for a,b,c,d in product(range(n+1),repeat=4):
            if a+b+c+d!=n or b+d==0:continue
            mult=F(factorial(n),factorial(a)*factorial(b)*factorial(c)*factorial(d))
            for x in (kp if b+d>=2 else [zero]):
                for y in (kp if b+d>=3 else [zero]):
                    z=diff(H,x,y)
                    if z not in kp:continue
                    J=[i for i in (x,y,z) if i!=zero]
                    I=list(map(kp.get,J))
                    if n==1:f=shift
                    if n==2:f=b2(I[0],I[-1] if len(I)==2 else 0,K,kind)
                    if n==3:f=F(-1,6)
                    key=(a,b,c,d)
                    if d==0:
                        if b==1:fixed[key][I[0]]=abs(mult*f)
                        if b==2:fixed[key][tuple(I)]=abs(mult*f)
                        if b==3:fixed[key][I[0],I[1]+I[2]]+=1
                        continue
                    sq=(mult*f)**2/prod(mass+i for i in I[b:])
                    for free in range(d+1):
                        # special matrix row bin when b=2
                        left=J[b:b+free]+(J[:1] if b==2 else [])
                        u=tuple(sum(t[m] for t in left) for m in range(3))
                        val[key][free,u,prod(I[:b])]+=sq
    return val,fixed
@lru_cache(None)
def cost_power(K,kind,key,theta):
    a,b,c,d=key
    if not d:
        values=bins(K,kind)[1][key]
        if b==1:return values[K]**2*up(F(1,K),theta)/sized[K]
        if b==2:return max(f*f*up(F(1,i*j),theta/2) for (i,j),f in values.items())
        # Cauchy on the pair, weighted by the mean K of the pair.
        bucket=Counter()
        H=next(i for i,k in grid.items() if k==K)
        for x,i in kp.items():
            for y,j in kp.items():
                k=kp.get(diff(H,x,y))
                if k:bucket[x]+=up(F(2,j+k),theta)
        return max(bucket.values())/36
    raise AssertionError(key)
@lru_cache(None)
def proposal(A,B):
    m=A+B
    out=[]
    if not m:return [(F(),F(),F(1))]
    for r in range(2,15,2):
        if r<m:continue
        x=F(m,r)
        h=min(F(B),2*x)
        c=up(energy[r],h/2)*up(radius[r],x-h/2)
        if m>h:c*=up(F(A,m-h),F(A,2))*up(F(B-h,m-h),(B-h)/2)
        out.append((x,h/2,c))
    return out
