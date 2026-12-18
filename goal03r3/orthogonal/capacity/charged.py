"""Tilted Wick bound for the same passive force. All scalars certified by intervals."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cubic import K,I,J,P,R,iv,sqrt,h,q,c,F,rr,add,sub,dot,lru_cache
from math import prod
iv.dps=43
delta=F(1,2)
D={v:1/(q0+delta) for v,q0 in K.items()}
H=sum(D.values())
Z=R('.19085')*sqrt(rr(prod(1+delta/q0 for q0 in K.values())))
alpha=[1-h*(R(Q)+rr(H)/2) for Q in q]

@lru_cache(None)
def constants(i):
    k=I[i]
    B={}
    for v,x in D.items():
        for u,y in D.items():
            r=add(v,u)
            B[r]=B.get(r,F(0))+x*y
    # D is the covariance for Wick pricing only. The derivative weights
    # retain the original bare Q, since the Gibbs Hessian dominates Q.
    def w(p): return F(abs(dot(k,p)),dot(k,k)*K[p]) if p in K else F(0)
    W={r:(w(sub(k,r))+w(add(k,r)))/2 for r in B}
    M=2*sum(v*W[r] for r,v in B.items())
    diag=8*sum(v*v*W[r]**2 for r,v in B.items())
    adjacent=48*sum(x*x*sum(y*W[sub(u,v)] for u,y in D.items())**2 for v,x in D.items())
    rho=max(t for r,t in W.items() if r!=(0,0,0))
    zero=W[(0,0,0)]
    return rr(M*M+diag+adjacent),rr(zero),rr(rho)

def peak(n,zero,rho):
    # b=norm^2, v=fourth integral - b^2. v>=0.
    def piece(b):
        r=zero*(b-rr(H))**2
        v=max(R(0),(24*n-r/rho).b)
        lo=max(R(0),(24*n-r/rho).a)
        return ((r+rho*v)**n*iv.exp(rr(delta)*b/2-(b*b+lo)/24)).b
    if n==0:return iv.exp(R('1.5')*rr(delta)**2).b
    assert 2*n/(R(25)-rr(H))+rr(delta)/2-25/R(12)<0
    # The function at every fixed v decreases beyond 25.
    res=40
    return max(piece(R([i,i+1])/res) for i in range(25*res))

@lru_cache(None)
def cubic(i,p):
    assert p in (4,6,8,12)
    m=p//2
    d2,zero,rho=constants(i)
    return sqrt((d2*peak(m-2,zero,rho)/Z)**(1/R(m))*m/4).b
if __name__=='__main__':
    print('shift, reference variance, partition lower',delta,float(H),float(Z.a))
    for i in J:
        print('leg, fourth, sixth, eighth, twelfth norms',i,*[float(cubic(i,p)) for p in (4,6,8,12)])
