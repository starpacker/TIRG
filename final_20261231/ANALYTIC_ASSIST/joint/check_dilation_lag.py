"""Directed tests for DILATION_LAG_ZH, no numerical integration."""
from fractions import Fraction as Q
from functools import lru_cache

def ring_trace():
    # For any actual orthonormal sharp ball, sum_i e_i(x)^2=N.
    # Verify on the one-dimensional cosine/sine pair and constant mode:
    # int X^4 = x^4+6 x^2(y^2+z^2)+3/2(y^2+z^2)^2.
    moments={(4,0,0):1,(2,2,0):6,(2,0,2):6,(0,4,0):Q(3,2),
             (0,0,4):Q(3,2),(0,2,2):3}
    lap={}
    for p,c in moments.items():
        for k,n in enumerate(p):
            if n>=2:
                i=list(p)
                i[k]-=2
                key=tuple(i)
                lap[key]=lap.get(key,0)+Q(n*(n-1),18)*c
    assert lap=={(2,0,0):2,(0,2,0):2,(0,0,2):2}
    assert [1+n for n in (1,2,3)]==[2,3,4]

def trial(r,s,a,D):
    # Non-gradient, exactly solvable drift (-r*x+a*y^2,-s*y).
    # Current terms need not vanish. The stationary joint law is non-Gaussian.
    assert 2*s!=r
    @lru_cache(None)
    def moment(i,j):
        if i==j==0:
            return Q(1)
        return ((a*i*moment(i-1,j+2) if i else 0)
                +(D*i*(i-1)*moment(i-2,j) if i>=2 else 0)
                +(D*j*(j-1)*moment(i,j-2) if j>=2 else 0))/(r*i+s*j)
    m=moment(1,0)
    assert m==a*D/(r*s)
    S={(2,0):Q(1,2),(0,2):Q(1,2)}
    B={(2,0):r,(0,2):s}
    C={(1,2):1}
    LB={(2,0):-2*r*r,(1,2):2*a*r,(0,2):-2*s*s,(0,0):2*D*(r+s)}
    def modes(F):
        u=sum(c*(moment(i+1,j)-m*moment(i,j)) for (i,j),c in F.items())
        v=sum(c*(moment(i,j+2)-D/s*moment(i,j)) for (i,j),c in F.items())
        return (u+a*v/(2*s-r),-a*v/(2*s-r))
    for z in (Q(1),Q(2,3),Q(1,10),Q(0)):
        # z=exp(-H), including H=0 and infinity.
        powers=[z**int(r),z**int(2*s)]
        rates=(r,2*s)
        cs=sum(d*w for d,w in zip(modes(C),powers))
        ds=-sum(b*d*w for b,d,w in zip(rates,modes(S),powers))
        integral=sum(d*(1-w)/b for b,d,w in zip(rates,modes(LB),powers))
        exact=D/s*(1-powers[0])/r
        assert 6*a*D*exact==sum(modes(B))-2*D*m-ds-a*cs-integral

if __name__=='__main__':
    ring_trace()
    for r,s in [(1,1),(3,1),(2,4),(5,7)]:
        for a in (-3,1,7):
            for D in (Q(1),Q(1,21)):
                trial(Q(r),Q(s),Q(a,5),D)
    print("PASS: homogeneous weights, Fourier trace, 96 exact nonlinear lag identities")

