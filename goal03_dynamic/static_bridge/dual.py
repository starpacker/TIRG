"""A method-specific obstruction to a common Gaussian L2 transfer price."""
from stein import *
from math import isqrt

def root(x):
    assert x>=0
    return F(isqrt(x*10**70//1),10**35)
def root_up(x):return root(x)+F(1,10**35)
def dotv(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def solve(A,b):
    m=[list(c)+[x] for c,x in zip(A,b,strict=True)]
    n=len(m)
    for i in range(n):
        assert m[i][i]>0
        m[i]=[v/m[i][i] for v in m[i]]
        for j in range(n):
            if i!=j:
                m[j]=[v-m[j][i]*w for v,w in zip(m[j],m[i])]
    out=[r[-1] for r in m]
    assert all(dotv(a,out)==z for a,z in zip(A,b))
    return out
def charge():
    # Independent, exact lower bound on the full L2 density mismatch.
    tests=[(zero,)*3,tuple(sorted((zero,(1,0,0),(-1,0,0)))),
            tuple(sorted((zero,(1,1,0),(-1,-1,0))))]
    rows=[action(x) for x in tests]
    # Fixed integer weights, no floating point optimization.
    c=[1,7,8]
    g=dotv(c,[d[()] for d in rows])
    norm2=sum(var(S)*dotv(c,[d.get(S,F()) for d in rows])**2
             for S in set().union(*map(set,rows)) if S)
    return g,norm2,root(g*g/norm2)
def run():
    cert=json.loads((here/'cert.json').read_bytes())
    tags={canon(S):i for S,i in target().items() if S}
    labels=sorted(tags)
    L=[k for k in labels if len(k)<=6]
    n=len(L)
    assert len(labels)==19 and n==17
    rows=[action(t) for t in L]
    G=[[d.get(S,F()) for S in labels] for d in rows]
    g=[d.get((),F()) for d in rows]
    t=[F(cert[tags[S]][0]) for S in labels]
    eps=root_up(sum(var(S)*(F(cert[tags[S]][1])-x)**2 for S,x in zip(labels,t)))
    def W(a,b):return sum(var(S)*x*y for S,x,y in zip(labels,a,b))
    H=[[W(a,b) for b in G] for a in G]
    w=solve(H,g)
    y=solve(H,[-W(a,t) for a in G])
    a=dotv(g,y)
    v=dotv(g,w)
    out=[x+dotv(c,y) for x,c in zip(t,zip(*G))]
    assert all(W(x,out)==0 for x in G)
    rho2=W(out,out)
    fixed=root(rho2+a*a/v)-eps
    free=root(rho2)-eps
    gap=F('0.000000919247048812473709')
    mean=F(cert['constant'][1])
    critical=root_up(v+max(0,gap+mean+a)**2/rho2)/(1-eps/root(rho2))
    gauss,norm2,lower=charge()
    return dict(projection_size=len(labels),control_size=n,
           rounding_norm=end(eps,True,34),fixed_center_floor=end(fixed),variable_center_floor=end(free),
           best_projected_center=end(mean+a),response_scale=end(root(v)),assumed_available_K_minus_six=str(gap),
           necessary_multiplier_upper=end(critical,True),test_Gaussian_mean=end(gauss),
           test_variance=end(norm2,True),density_mismatch_lower=end(lower),
           common_L2_method_fails=lower>critical,physical_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
