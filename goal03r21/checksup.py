"""Independent deterministic checks for the frozen 03R.21 polynomial envelopes.

Run with python -B goal03r21/checksup.py. No static samples or paths needed.
The exact checks cover the algebra, actual transform grids and rank budgets.
They do not enclose the upstream field evaluation or arbitrary BLAS calls.
"""
from fractions import Fraction as F
from math import comb, factorial, lcm
from collections import defaultdict
import sup as S
import numpy as np

lam=F(1,20)
beta=F(1,200)
t5=F(273,10**7)
gamma=(1,3,6)  # d/dW psi = W * gamma(s²)
one=F(1)
Z,G,N,U,R,H,f,g,T3,T4=range(10)


def terms(far):
    """Terms indexed by (input column, power of r, power of d).

    Gamma(r*d*d) multiplies the drift and trace. The first-order drift is
    already included in G so only Gamma-1 multiplies the unsigned R.
    """
    out=defaultdict(F)
    for j,p,v in [(G,1,one),(H,2,one),(T3,3,one),(T4,4,one),(Z,5,t5)]:
        out[j,0,p]+=v
    for a,b in enumerate(gamma):
        # lam Gamma (N - (f + g*r)d² - beta*r²*d⁴)
        x=lam*b
        out[N,a,2*a]+=x
        out[f,a,2*a+2]-=x
        out[g,a+1,2*a+2]-=x
        if not far or a==2:
            out[Z,a+2,2*a+4]-=x*beta
        if a:
            out[R,a,2*a+1]+=x
            out[U,a,2*a]+=2*a*x
    return out


def algebra():
    raw=terms(False)
    for j,row in enumerate(np.eye(10)):
        z,G0,n,u,d,h,F0,G1,b,c=row
        p=S.m.coeff(G0,n,u,d,h,F0,G1,.05,3.,6.,.005*z,b,c,.0000273*z)
        for i,k in np.ndindex(p.shape):
            y=raw.get((j,i,k),F())
            assert abs(F(float(p[i,k]))-y)<=abs(y)/10**14
    # u=t/6 >= 1, d=u² d0. Nonnegative terms can grow up to u^16.
    # f(6u)>=u*f_far and g(6u)>=-1. Dropping just the d^4,d^6
    # beta terms avoids scaling a negative term in the wrong direction.
    powers=(0,5,4,4,5,3,1,0,2,1)
    far=terms(True)
    assert set(raw)-set(far)=={(Z,2,4),(Z,3,6)}
    for j,a,p in far:
        coeff=far[j,a,p]
        if j in (f,g):
            assert coeff<0
        elif coeff<0:
            assert j==Z and (a,p)==(4,8) and p*2==16
        assert coeff==raw[j,a,p] and p*2+powers[j]<=16
    assert F(".04058")*F("2.974")>F(".04")
    print("algebra and distant dilation: exact monomials, maximum exponent 16")


def powergrid(points,n,infinite):
    """On [a,b], elevate (a(1-t)+bt)^j by multiplying by (1-t+t)^(n-j).
    Emit rows as (list of integer numerators, common denominator).
    """
    for a,b in zip(points,points[1:]):
        a,b=F(float(a)),F(float(b))
        assert 0<=a<b
        for i in range(n+1):
            z=[]
            for j in range(n+1):
                y=sum(comb(j,t)*comb(n-j,i-t)*a**(j-t)*b**t
                      for t in range(max(0,i-n+j),min(i,j)+1))/comb(n,i)
                z.append(y)
            den=lcm(*(u.denominator for u in z))
            yield [int(u*den) for u in z],den
    if infinite:
        # d=d_max+v, v>=0. The constant joins the endpoint and the
        # other eight powers must each have nonpositive coefficients.
        a=F(float(points[-1]))
        for i in range(n+1):
            z=[comb(j,i)*a**(j-i) if j>=i else F() for j in range(n+1)]
            den=lcm(*(u.denominator for u in z))
            yield [int(u*den) for u in z],den


def test_grid(rgrid,dgrid,far):
    assert F(float(rgrid[0]))<=1/F("83.974")
    assert F(float(rgrid[-1]))>=1/F("2.974") and dgrid[0]==0
    A=list(powergrid(rgrid,4,False))
    B=list(powergrid(dgrid,8,True))
    mat,mag,ray=S.linear(rgrid,dgrid,far)
    assert mat.shape==mag.shape==(10,len(A)*len(B))
    assert np.array_equal(ray,np.tile(np.arange(len(B))>=len(B)-8,len(A)))
    den=10**7
    polys=[[] for _ in range(10)]
    for (j,i,k),v in terms(far).items():
        assert (den*v).denominator==1
        polys[j].append((i,k,int(den*v)))
    # Check every signed transform entry against an integer rational value.
    # The absolute majorant is checked separately, not deduced from the sign.
    for index,(a,ad) in enumerate(A):
        for slot,(b,bd) in enumerate(B):
            scale=ad*bd*den
            p=index*len(B)+slot
            for j,poly in enumerate(polys):
                vals=[a[i]*b[k]*v for i,k,v in poly]
                y=sum(vals)
                w=sum(map(abs,vals))
                lo,ld=float(mat[j,p]).as_integer_ratio()
                hi,hd=float(mag[j,p]).as_integer_ratio()
                assert abs(lo*scale-y*ld)*10**13<=w*ld
                assert abs(hi*scale-w*hd)*10**13<=w*hd
    return mat.size


def grids():
    # Recover precisely the grids in use, including floating geomspace.
    calls=[]
    linear=S.linear
    def record(r,d,far):
        calls.append((r,d,far))
        return linear(r,d,far)
    S.linear=record
    try:
        for far in (False,True):
            for level in range(3):
                S.bounding(np.eye(10),far,level)
    finally:
        S.linear=linear
    assert len(calls)==6
    print("transform entries checked to 1e-13 of cancellation-free majorant",
          sum(test_grid(*args) for args in calls))


def source(x,t,kind):
    """Reconstruct the translated data by differentiating scalar Taylor
    majorants. Columns correspond to evaluate.py, not the pilot file.
    """
    guard=F(1,10**6)
    z=[v+guard for v in x]
    t=F(t)
    # M(x) >= fQ+gI, or M >= D >= fQ+gI after displacement.
    base=x[16+min(kind,2)]-guard
    if kind<2:
        assert not t
        m=(base,-F(4*kind,5))
    else:
        slope=F(2029,50000)
        k0=F(2,50)
        # d(t)=.04058 t K+.04 t Pi0 <= .04058 t Q+
        # (.04-.04058*2.974)t I.
        m=(base-t*slope,-one+t*(F("2.974")*slope-k0))
        if kind==3:
            assert t==6
            m=(min(0,base)-t*slope,-one)
    dforce=sum(z[a+7]*t**a for a in range(1,6))
    dnoise=z[14]*t+z[15]*t*t
    # x[2]=-lambda_min/2, x[3]=-lambda_max.
    # For the linear component only, the full Hessian op norm is needed.
    half=max(0,z[2])
    hnorm=max(half,(-x[3]+guard)/2)
    A=(0,z[0],half,z[4],z[5],t5)
    def tay(j):
        return sum(comb(i,j)*A[i]*t**(i-j) for i in range(j,6))
    U=tay(1)+2*(hnorm-half)*t+lam*dforce
    return (one,U,(z[13]+dnoise)**2,(z[6]+dnoise)**2,z[7]+dforce,
            tay(2),*m,tay(3),tay(4))


def mapping():
    x=[F(2*j+1,1024) for j in range(19)]
    # Distinguish both Hessian and radial branches in the 19-column map.
    rows=[]
    for a,b,c in [(19,-1,457),(-5,-256,473),(611,-31,-11)]:
        y=x.copy()
        y[2],y[3],y[18]=F(a,1024),F(b,1024),F(c,1024)
        rows.append(y)
    X=np.array(rows,float)
    cases=[(0,0),(0,1)]+[(F(k,8),2) for k in range(1,49)]+[(6,3)]
    for t,kind in cases:
        got=S.arrays(X,float(t),kind)
        ref=np.array([source(a,t,kind) for a in rows],float)
        np.testing.assert_allclose(got,ref,atol=3e-16,rtol=1e-13)
    # s²/d² lies in [1/83.974,1/2.974]. Check both endpoint
    # frequencies and all intermediate shells for the D-shift majorant.
    for k in range(82):
        bound=F(".04058")*(k+F("2.974"))+F(".04")-F(".04058")*F("2.974")
        assert bound>=F(".02")*(2*(k==0)+F("2.029")*k)
    print("19 inputs mapped, nominal and all displaced cases",len(cases))


def ranks():
    # Taylor upper for exp(-x²/2) integrated termwise. Lower 2.50662827
    # for sqrt(2*pi) follows from Machin's alternating arctangent sums.
    def atan(n,K):
        return sum((-1)**j*F(1,n**(2*j+1)*(2*j+1)) for j in range(K))
    pi0=16*atan(5,20)-4*atan(239,5)
    norm=F("2.50662827")
    assert norm**2<2*pi0
    assert S.n==163840
    assert list(S.ranks)==[0,3,8,20,64]
    assert list(S.levels)==[3795,3677,3575,3440,3215]
    for k,q in zip(map(int,S.ranks),map(int,S.levels)):
        x=F(q,1000)
        u=sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(61))
        p=F(int((F(1,2)-u/norm)*10**12),10**12)
        assert 0<p<1
        # Binomial CDF <= exp(-p(N-k))*sum_{j<=k}(Np)^j/j!.
        s=sum((S.n*p)**j/factorial(j) for j in range(k+1))
        a=p*(S.n-k)-12
        assert a>0 and s<sum(a**j/factorial(j) for j in range(221))
        print('rank, Phi^-1, certified tail floor, risk below exp(-12)',
              k+1,float(x),float(p))
    assert 48*len(S.ranks)+len(S.ranks)==245


if __name__=='__main__':
    algebra()
    mapping()
    grids()
    ranks()
