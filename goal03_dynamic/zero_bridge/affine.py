"""Projecting the density against all scalar stationary identities."""
from scalar import *
import sys
sys.path.insert(0,str(here.parent/'static_bridge'))
from dual import solve,dotv
def run():
    K=coeffs()[0][0]
    b=[2*x for x in B];b[1]+=m
    assert 2*kappa>m
    J=coeffs(2100,b)[0][1]
    # Gaussian integral, with pi from the convergent Machin series.
    def atan(n,L):
        return sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(L))
    pi=16*atan(5,51)-4*atan(239,50)
    budget=hi(2*pi/m)*J/K**2-1
    # Hermite monomials are unnecessary in this small one-dimensional Gram matrix.
    def effective(i):
        return [(i+j-1,i*w) for j,w in enumerate(B)]+([(i-2,F(i*(i-1)))] if i>1 else [])
    g=[sum(w*mom(k) for k,w in effective(i)) for i in range(1,9)]
    def Gram(i,j):
        return sum(x*y*mom(k+l) for k,x in effective(i) for l,y in effective(j))+i*j*var(i+j-2)-g[i-1]*g[j-1]
    G=[[Gram(i,j) for j in range(1,9)] for i in range(1,9)]
    r2=dotv(g,solve(G,g))
    norm=hi(sum(t[1]**2*factorial(k)/m**k for k,t in enumerate(A) if k)+
           sum(max(abs(x) for x in t)**2*factorial(k)/m**k for k,t in enumerate(C))/F(tab['variance_min_ge']))
    remainder=hi(budget-r2)
    theta=F(json.loads((here/'scalar.json').read_bytes())['theta'][1])
    c=json.loads((here.parent/'static_bridge/cert.json').read_bytes())
    H2=sum(F(c['H'+str(j)][0])**2*2*factorial(j)/(24*m**j*(9+m)*(45+m)*(18+m)**2) for j in range(5))
    h0=rt(H2)
    delta=F('0.000000919247048812473709')
    cap=(delta+theta+remainder*norm)/h0
    return dict(affine_reference_norm_upper=fmt(hi(budget),True),eight_confirmed_tests_norm_lower=fmt(rt(r2)),
                affine_remainder_upper=fmt(remainder,True),target_affine_norm_upper=fmt(norm,True),
                center_uncertainty_upper=fmt(remainder*norm,True),H_perp_floor=fmt(h0),
                multiplier_cap=fmt(cap,True))
if __name__=='__main__':print(json.dumps(run(),indent=1))
