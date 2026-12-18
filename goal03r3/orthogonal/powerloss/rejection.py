"""A deterministic midpoint lower bound for rejected squared power increments.
Only the auxiliary Gaussian is tilted. No new random inputs or steps.
"""
from single import h,iv,R,sqrt,K,q,j,mu,P,beta,data,M,add,neg,V0
from math import prod
from functools import lru_cache
n=123
Qmax=max(K.values())
S=lambda k:sum(i**k for i in K.values())
assert Qmax==82 and S(2)>45*Qmax**2
def tr(k,r=1):
    return sum(R(i)**k/(1-h*i/2)**r for i in K.values())
def tilted(i):
    return 1/(1-h*i/2)
b=tilted(Qmax)
bj=tilted(q)
nz=tr(0)

def static():
    # Subscript F means Gibbs tilted by the visible squared modulus.
    _,_,vm,v=data()
    # B_F = E_F integral x². Weighted integration by parts for V_F.
    B=(beta.b+(2*v+sqrt((M[j]-vm*q*q)*V0)/q)/mu.a).b
    energy=sum(R(t)/(t+B/2) for i,t in K.items() if i not in (j,neg(j)))
    energy+=8*q/(q+B/2+1/mu.a)
    V=(6*(n+2-energy)).b
    # E_F V² uses the K+1.6 reference and the corrected normalization event.
    r=R('1.8')+sqrt(R('3.24')+24)
    V2=(r**4*iv.exp(R('.3')*r-r*r/24)/((q+R('.6'))*mu.a*R('.61713520'))).b
    assert V>0 and V2>0
    G2=S(1)+n*B/2+2/mu.a
    BG2=S(1)*B+n*V/2+2*(n+2)+2*beta.b/mu.a+4
    # D^2 = ||Q² x||². Distinct-plane bound from the even gap, including k=0.
    D2=sum(t**3*P.joint(j,k)/(q*mu.a) for k,t in K.items())
    J2=S(2)+S(1)*B+n*V/4
    tracej=2*q+beta.b
    sdB=sqrt(P.applied(j,(0,0,0))/(q*mu.a))
    cov=2*(n+2)+4+2*sdB/mu.a
    sd=sqrt(2*J2+n*(n+2)+4*tracej/mu.a+6*n-(2/mu.b)**2+n*n*sdB**2/4+n*cov)
    L= (S(3)-Qmax**3)/sqrt(1+D2)-sqrt(45*V/(2*mu.a))
    def projected(short):
        k=2 if short else n
        t1=k*q if short else S(1)
        t2=k*q**2 if short else S(2)
        t3=k*q**3 if short else S(3)
        J3=t3+3*t2*B/2+(2*t1+k*Qmax)*V/4+k*sqrt(R(45)*V*V2)/8
        D3=k*n*B
        j2=k*q*q+k*q*beta.b+k*34/R(4) if short else S(2)+S(1)*beta.b+n*34/R(4)
        j2p=2*q*q+2*q*beta.b+2*34/R(4)
        return J3+D3+j2p/mu.a+4*sqrt(k*B*j2/mu.a)
    return B,V,V2,G2,BG2,sd,L,projected(False),projected(True)

def mixed(k):
    # kth absolute moment of a point evaluation of Z after the Z_u²/bj tilt.
    assert k%2==0
    return prod(range(1,k,2))*nz**(k//2)*(1+2*k*bj/nz)
@lru_cache(None)
def volume():
    from collections import Counter
    counts=Counter(add(i,j) for i in K for j in K)
    return max(sum(counts[add(i,j)] for i in K) for j in K)
def correction(B,V,V2,G2):
    # U = -L.Z + third chaos/3 plus correction for nz−n and terms with h.
    def chaos(maxq):
        m=R(maxq)
        # Wick-ordered triple with at most one Q. A projection against a
        # unit vector x. The directional derivative has three positions.
        ordinary=6*b**3*m*m*volume()
        derivative=2*bj*2*b**2*9*m*m*n*2
        return sqrt(ordinary+derivative)
    wick=chaos(1)*sqrt(B)/3
    linear=(nz-n)*sqrt(3*b*B)
    Qterm=h/4*(chaos(Qmax)+(nz*Qmax+2*tr(1))*sqrt(3*b))*sqrt(B)
    Gterm=h/12*(chaos(1)+3*nz*sqrt(3*b))*sqrt(G2)
    # Spatial Cauchy and Holder for product of two projections.
    Jterm=h/8*sqrt(sqrt(V*V2)*mixed(6))
    last=h*h/48*sqrt(B*mixed(10))
    return wick,linear,Qterm,Gterm,Jterm,last

def remainder(B,V,V2,BG2):
    # W1 = h²/8 (||R||² + |G.D|) + h³/64 ||D||².
    Q4=tr(2)**2+2*tr(4,2)+4*bj*q*q*tr(2)+8*bj**2*q**4
    root=lambda t:sqrt(sqrt(t))
    R4=root(Q4)+root(V2*mixed(4))/2+h/12*root(mixed(12))
    GD=sqrt(BG2*mixed(4))
    D4sq=sqrt(V*mixed(8))
    return h*h/8*(R4**2+GD)+h**3/64*D4sq

def signed(B,V,G2,sd,L,T,Tj,rem):
    # Cov_F(E_Z |U|, ||G||²). Use IBP in the Gibbs generator for the
    # leading Gaussian absolute moment. This is a one-sided upper price.
    Bbar=sqrt(P.applied(j,(0,0,0))/(q*mu.a))
    normsd=sqrt(b*T-L**2)
    Jterm=(Qmax+sqrt(45*V)/2)*(sqrt(T)+n*sqrt(B))
    # Use E_F sqrt(V) ≤ sqrt(E_F V) in the quartic spatial bound.
    cubic=R(45)**R('.75')*V**R('.25')*sqrt(G2**2+sd**2)
    deriv=sqrt(b)*(Jterm+cubic+n*sqrt(G2))
    price=deriv+(sqrt(2*(2*q+beta.b)/mu.a)+n*Bbar/2)*normsd
    anisotropy=sqrt(bj*Tj)*sd
    return sqrt(2/iv.pi)*(price+anisotropy)+rem*sd

def loss(verbose=False):
    B,V,V2,G2,BG2,sd,L,T,Tj=static()
    k=sqrt(2/iv.pi)
    err=correction(B,V,V2,G2)
    rem=sum(err)
    lo=k*L-rem
    hi=sqrt(b*T+2*bj*Tj)+rem
    cond=k*sqrt(b*T+3*bj*Tj)+rem
    assert hi.b>cond.b>lo.a>0
    W1=remainder(B,V,V2,BG2)
    tilt=-sum(iv.log(1-h*t/2) for t in K.values())/2
    cov=min((sd*sqrt(cond.b**2-lo.a**2)).b,signed(B,V,G2,sd,L,T,Tj,rem).b)
    exponent=tilt-h*G2/4-h*cov/(4*lo.a)-W1*(hi.b/lo.a)
    bound=4*h*mu.a*bj*lo.a*h*sqrt(h/8)*iv.exp(exponent)
    assert bound>0
    if verbose:
        print('weighted B V V² G² BG² sd L L² plane',*[float(x.b) for x in (B,V,V2,G2,BG2,sd,L,T,Tj)])
        print('Wick volume, errors',volume(),*[float(x.b) for x in err])
        print('weighted U lower, RMS, conditional RMS, W1',*[float(x.b) for x in (lo,hi,cond,W1)])
        print('tilt, central, sd coefficient, signed term, exponent',*[float(x.b) for x in (tilt,h*G2/4,h*sd/4,h*cov/(4*lo.a),exponent)])
        print('rejection credit, fraction of old jump',bound.a,(bound/data()[0]['jump']).a)
    return bound.a
if __name__=='__main__':loss(True)
