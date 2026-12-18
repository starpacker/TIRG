"""Certified scalar Gaussian integration on an MH proposal line.
The 122 transverse coordinates are fixed data. No new proposals or paths.
"""
from ray import Q,h,fixture,ray,poly
from math import comb,factorial
from mpmath import iv
iv.dps=50
R=iv.mpf
I=iv.mpc
def r(x):
    s=Q(x)
    return R(s.numerator)/s.denominator
def cis(x):return I(iv.cos(x),iv.sin(x))
def rect(err):
    t=R([-1,1])*err
    return I(t,t)
def shift(D,c,a):
    return [a**j*sum(comb(k,j)*D[k]*c**(k-j) for k in range(j,len(D))) for j in range(len(D))]
def weighted(A,S,D,t,external=Q(1,2)):
    """Conditional expectation of exp(i t(u)) times the branch. All input polynomial coefficients rational."""
    assert A>=0
    if A>Q(15,2):return I(0),{'cutoff':True}
    assert len(S)==len(t)==2 and len(D)<=7
    b=external
    assert b>2*h*abs(S[1])
    C=r(S[0]-A+h*S[1]**2)
    outer=2*iv.exp(C-r((b-2*h*abs(S[1]))**2/(4*h)))
    M=abs(S[0])+b*abs(S[1])
    drive=iv.exp(r(M-A))*r(M**211/factorial(211))
    norm=1/iv.sqrt(r(4*h)*iv.pi)
    res=I(0)
    err=outer+drive
    cells=ambiguous=0
    d=52
    cap=4
    stack=[(Q(0),b)]
    while stack:
        c,a=stack.pop()
        J=shift(D,c,a)
        s=J[0]
        spread=sum(abs(q) for q in J[1:])
        mix=abs(s)<spread
        if mix and a>Q(1,2**53):
            stack.extend(((c-a/2,a/2),(c+a/2,a/2)))
            continue
        # At sign-ambiguous cells replace max(D,0) by the nonnegative center.
        if s<=0:J=[Q(0)]
        elif mix:J=J[:1]
        B=[-y for y in J]+[Q(0)]*(7-len(J))
        B[0]+=S[0]-A+c*S[1]-c*c/(4*h)
        B[1]+=a*(S[1]-c/(2*h))
        B[2]-=a*a/(4*h)
        z=a*t[1]
        budget=sum(abs(q)*cap**k for k,q in enumerate(B[1:],1))+abs(z)*cap
        if budget>12:
            stack.extend(((c-a/2,a/2),(c+a/2,a/2)))
            continue
        if mix:
            ambiguous+=1
            err+=norm*r(2*a*spread)*iv.exp(r(M-A))
        terms=[(j,I(r(j*u),r(z if j==1 else 0))) for j,u in enumerate(B) if j and (u or (j==1 and z))]
        G=[I(1)]
        for i in range(1,d+1):
            G.append(sum(co*G[i-j] for j,co in terms if j<=i)/i)
        scale=norm*r(2*a)*iv.exp(r(B[0]))
        res+=scale*cis(r(t[0]+c*t[1]))*sum(G[i]/(i+1) for i in range(0,d+1,2))
        err+=scale*iv.exp(r(budget))/cap**(d+1)
        cells+=1
    return res+rect(err),dict(cells=cells,mixed=ambiguous,error=float(err.b),drive=str(drive.b),outer=float(outer.b))
def kernel(arm,wave):
    A,S,D,theta,old=arm
    zero=[Q(0)]*2
    phi,meta=weighted(A,S,D,[wave*q for q in theta])
    yes,meta1=weighted(A,S,D,zero)
    mass,meta2=weighted(A,S,[Q(0)],zero)
    no=mass.real-yes.real
    z=phi+cis(r(wave*old))*no
    return z,mass.real,yes.real,no,meta,meta1,meta2
def main():
    X,W,n=fixture(1,Q(46,25))
    A,S,D,theta,old=arm=ray(X,W,n)
    print('A,S,D coefficients',A,S,D)
    print('theta,old',theta,old)
    print('drive and threshold test',float(A),float(poly(D,Q(-1,10))),float(D[0]))
    assert poly(D,Q(-1,10))>0>D[0]
    z,mass,yes,no,*meta=kernel(arm,Q(67))
    print('conditional characteristic',z)
    print('conditional mass, accept, reject',mass,yes,no)
    print('budgets',*meta)
    assert yes>0 and no>0 and mass>0 and mass<R('.99')
    assert max(float(z.real.delta),float(z.imag.delta))<1e-20
    assert abs(z)<mass
    return z,mass,yes,no
if __name__=='__main__':main()
