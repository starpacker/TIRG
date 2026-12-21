"""A necessary charge for the 102-control real-Fourier displacement proof."""
from gram import *
grid=10**22
divisor=grid**2
@cache
def top(i,p,b,r):
    return max(j.planes(i,p,b,r))
@cache
def minimum(i,b,r,d):
    return min(F(j.A.inputs[str(p)]['s'])**(2*i-p)*F(i,p-i)**d/top(i,p,b,r)
               for p in range(i+i%2,min(14,2*i)+1,2) if p>i)/(1<<max(0,b-1))
@cache
def omega(z,h):
    tally=Counter()
    for (b,r,g,n),v in jets(z,h).items():
        i=b+g
        tally[i]+=v*minimum(i,b,r,n-i)
    return sum(isqrt((t*divisor)//(factorial(i)*500**i)) for i,t in tally.items())**2
def weight(U):return omega(U.count(Z),tuple(sorted(q[i] for i in U if i!=Z)))
def run1():
    G,m,n=build(weight,divisor)
    info={}
    for k,delta in base().items():
        d=[F(v,D) for v in m[:-1]]+[F(m[-1],D)+delta]
        x=F(3,5)
        t=pos(G,d,x,DEN*divisor)
        info[k]=dict(partial_lower=j.lower(delta),price_fraction_still_infeasible=str(x),
                     min_schur_pivot=t)
    return dict(unit='1e-6',controls=102,nonconstant_orbits=n,distinct_shells=omega.cache_info().currsize,
       price='a_tri/joint HS with normalized plane mixtures, j<p<=min(14,2j)',rows=info,
       physical_counterexample=False,gate_D=False)
if __name__=='__main__':print(json.dumps(run1(),indent=1))
