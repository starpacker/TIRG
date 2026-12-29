"""D-B06. Rational checks only, no simulation or fits."""
from fractions import Fraction as Q

def atan_ball(d):
    s = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(8))
    return s, s+Q(1,17*d**17)
u,U = atan_ball(5)
w,W = atan_ball(239)
p,P = Q('3.14159'), Q('3.14160')
assert p < 16*u-4*W < 16*U-4*w < P
e=Q(1,10**6)
nlo,nhi=4*p/3*(1-e)**3,4*P/3*(1+e)**3
n=Q('4.189')
s0,s1,tr=map(Q,['4.1885','3.1414','5.401'])
assert s0 < nlo-e**3 and nhi < n
assert s1 < p*(1-e)**4-e*nhi
assert tr*nlo > 9*(4*P/5*(1+e)**5+(2*e+e*e)*nhi)
print('cube sandwich verified for R>=10^6')
a2=Q('.0972')
def bound(tlo,delta,eg0,upper,minima):
    d=Q(1,18)-a2/(16*delta)
    rhs=n-(9-delta)*eg0
    assert d>0 and rhs>0
    for t in tlo,Q(1):
        z=6*(upper-tr-t)
        assert z>0 and d*z*z+t*z>rhs
    lowA=s0*s0/(n*upper)
    lowG=s1*s1/(n*upper)
    assert lowA>minima[0] and lowG>minima[1] and a2*lowG**2>minima[2]**2
    print(f'{tlo} <= tau <= 1, delta={delta}, Lambda<{upper} : EA>{minima[0]}, EG>{minima[1]}, aEG>{minima[2]}')
bound(-1,9,0,Q('8.026'),list(map(Q,['.521','.293','.091'])))
bound(Q('-.25'),9,0,Q('7.037'),list(map(Q,['.595','.334','.104'])))
bound(Q('-.25'),1,Q('.334'),Q('6.65'),list(map(Q,['.629','.354','.110'])))
lam, beta, x = Q('-.146'), Q('.100'), Q('1.9')
assert Q('-.25')+Q('.629')/6>lam
assert x**3/18+lam*x>beta
assert beta/x-x*x/72>Q('.00249')
print('secant > .00249 on E F >= -.010')
r=Q('.06')
assert r+6*r*r+24*r**3 < Q('.091')
assert 24*Q('.15')**3<Q('.091')
print('three-coefficient bound > .06, two small imply limsup r2 <= -.15')
print('all checks passed, theory only')


# Directional Fisher via completed square and translation invariance.
def directional(tlo,delta,eg0,zmax,l0,chi,maxcost,power):
    d=Q(1,18)-a2/(16*delta)
    M=n-(9-delta)*eg0
    for t in tlo,Q(1):
        z=6*(l0-t)
        assert z>0 and d*z*z+t*z>M
        assert d*zmax*zmax+t*zmax>M
        c=t*t+M/(36*d)+max(0,t*(Q(1,3)-1/(36*d)))*zmax
        assert c<chi**2
    gmax=Q('1.16')
    assert (n+Q(1,4)/(Q(1,18)-a2/16))/8<gmax
    assert l0+2*a2*gmax/9 < chi
    assert (l0+chi)/2 < maxcost
    # integrate radial decreasing lower bound with shell bins, then delete k=0
    bins=4096
    integ=sum(Q(i**3-(i-1)**3,bins**3)/(maxcost+9*(Q(i,bins)+e)**2) for i in range(1,bins))
    amax=4*p/3*integ-e**3/maxcost
    assert amax>power
    print('directional: tau >=',tlo,' I/V < K +',maxcost,' EA >',power)
directional(-1,9,0,Q('21.75'),Q('2.63'),Q('2.66'),Q('2.65'),Q('.582'))
directional(Q('-.25'),1,Q('.334'),Q('8.62'),Q('1.25'),Q('1.37'),Q('1.32'),Q('.750'))
lam,x=Q('-.125'),Q('1.81')
assert x**3/18+lam*x>beta and beta/x-x*x/72>Q('.0097')
print('improved secant > .0097 on E F >= -.010')

