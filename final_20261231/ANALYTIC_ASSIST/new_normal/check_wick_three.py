"""Rational enclosures for all Wick degrees 1-3, true zero Fourier mode.
Uses the normal-form interval inequalities proved by check_wick_return.py.
This is a deterministic inequality check with integer outward rounding.
"""
from fractions import Fraction as F
from math import isqrt

a=F('.312')
gamma=F('.001')
R0=10**6
N=4096
Q=10**12
top=F('4.1888') # 4*pi/3 upper bound
tail=top*((1+F(1,R0))**3-1)
ceil=lambda x,y=1:-(-x//y)
def down(f):
    return (Q*f.numerator)//f.denominator
def up(f):
    return ceil(Q*f.numerator,f.denominator)
def sqrtup(f):
    return F(isqrt(Q*Q*f.numerator//f.denominator)+1,Q)

# Integrate stepwise upper envelopes on the unit ball.
shell=[]
for j in range(N):
    p=max(0,j*Q//N-Q//R0)
    shell.append((3*j*j+3*j+1,9*p*p//Q))
shell.append((ceil(N**3*tail/top),0)) # outer error; all decreasing factors bounded at 0
def sums(lo,hi):
    S2=U=U1=A=A2=0
    r=down(lo)
    t=up(hi)
    for w,z in shell:
        d=r+z
        c=ceil(Q*Q,d)
        rc=ceil(Q*t,t+z)
        s=ceil(c*(isqrt(c*Q)+1),Q)
        f=ceil(Q*c,2*d+r)
        S2+=w*c*c
        U+=w*s
        U1+=w*s*rc
        A+=w*f
        A2+=w*f*(Q+2*rc)
    fac=top/(Q**2*N**3)
    return [F(up(fac*e),Q) for e in (S2,U*Q,U1,A*Q,F(A2,3))]

def contraction(M,rate):
    # Positive pivots of the Z-matrix rate I-M imply a nonnegative inverse.
    Z=[[(rate if i==j else 0)-v for j,v in enumerate(row)] for i,row in enumerate(M)]
    for i in range(len(Z)):
        if Z[i][i]<=0: return False
        for j in range(i+1,len(Z)):
            k=Z[j][i]/Z[i][i]
            Z[j]=[x-k*y for x,y in zip(Z[j],Z[i])]
    return True
for j in range(60,170):
    l,h=F(j,100),F(j+1,100)
    lo=max(F('.22'),l*l/9+F('.311')*F('.415')/h)
    hi=min(F('.45'),h*h/9+a*F('.44')/l)
    S2,U,U1,A,A2=sums(lo,hi)
    B0=max(h/6,a-l/6)
    B=max(h/6+a/4,a-l/6)
    Z=lo/(lo-gamma)
    M=[
        [0,h*S2/3,U*U/2,U*(U+2*U1)/6],
        [B0/lo,S2/6,12*B*A,12*B*A2],
        [1/(18*lo),a/36,A,A2],
        [0,B0/lo-F('.311')/36,0,0]
    ]
    assert contraction(M,F('.99')/Z), (l,h,lo,M)
print("PASS: all 110 shift cells have weighted kernel spectral radius < 0.99")

# L4 multiplier bounds. Derivative factors use the upper shell radius.
for l,h,r in [(F('.6'),F('1.2'),F('.22')),(F('1.2'),F('1.5'),F('.26')),(F('1.5'),F('1.7'),F('.32'))]:
    if l>1:
        assert F('.311')*F('.415')*9/2 < l**3
        assert l*l/9+F('.311')*F('.415')/l > r
    P=[0]*4
    T=[0]*4
    for j,(w,z) in enumerate(shell):
        p=min(Q,ceil((j+1)*Q,N)+Q//R0)
        d=down(r)+z
        c=ceil(Q*Q,d)
        h1=ceil(Q*Q,2*d+down(r-gamma))
        t=Q
        for i in range(4):
            P[i]+=w*c*c*h1*t
            T[i]+=w*h1*t
            t=ceil(t*p*p,Q**2)
    P=[top*v/(Q**4*N**3) for v in P]
    T=[top*v/(Q**2*N**3) for v in T]
    I=lambda i,j:sqrtup(P[i]*T[j])
    b=h/6
    U0=I(0,0)
    U1=b*U0+a*I(1,1)
    Ux=U1+a*I(2,0)
    U2=b*b*U0+a*b*(2*I(1,1)+I(2,0))+a*a*(I(3,1)+I(2,2))
    M=[[8*U2/(2*r-gamma),4*Ux/(2*r-gamma)],[2*U1/3,U0/3]]
    assert contraction(M,F('.9')), (l,h,M)
print("PASS: zero-mode L4 multiplier self-coupling spectral radius < 0.90")

