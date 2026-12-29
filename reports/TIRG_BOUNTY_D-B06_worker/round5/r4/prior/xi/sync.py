"""D-B06. Exact rational certificate; no trajectory, random seed or numerical quadrature."""
from fractions import Fraction as F
from math import isqrt
Q=lambda x:F(str(x))
def show(x):return str(x*10**6//1)
def invtan(x,n=9):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
    return sorted([a,a+(-1)**n*x**(2*n+1)/(2*n+1)])
l,h=invtan(F(1,5));x,y=invtan(F(1,239))
pi,pihi=16*l-4*y,16*h-4*x
def sqrt(x):
    k=isqrt(x*10**32//1)
    return F(k,10**16),F(k+1,10**16)
amin,amax=map(Q,[5.6118,5.6121])
assert amin**2<18**2*Q(.0972)<amax**2
d=Q(.0486)
i,j,k=map(Q,[.30,.54,.16]);assert i+j+k==1
u=Q(.055)
G=Q(.466)
assert 4*pihi/27<G and 2*G**2/3<Q(.145)
assert 8*pihi**2/81*(F(4,3)-F(1,2)+F(1,48))<Q(.85)
cost0=4*d/j*(G+u+Q(.145)/(4*u))+(amax-8*d/j)**2*Q('.85')/(648*k)
cost2=4*d/j*(G-2*u)
cost4=d/(4*i)+4*d*u/j
beta=1-cost4
assert beta>0
def gram(t,r,x):
    a,b,f,e,l,h=x
    # positive block via lower triangular factors
    M22=F(9,4)/beta+a*a
    M23=-F(3,4)/beta+a*b
    M33=F(1,4)/beta+b*b+f*f
    D1=[(3-M22)/2,-F(3,2)-M23,(18*t-cost2-M33)/2]
    D2=[F(1,2),e,l]
    D3=[-F(3,2)-e,9*(t-r)-l,h]
    arr=[]
    for p,q,o in zip(D1,D2,D3):
        y=(q-F(3,2)*p/beta)/a
        z=(o+p/(2*beta)-b*y)/f
        arr.append([p,y,z])
    def H(n,m):
        p,y,z=arr[n]; P,Y,Z=arr[m]
        return p*P/beta+y*Y+z*Z
    L=2*h+18*t
    ulo,uhi=sqrt(r/9)
    alow=invtan(ulo)[0]
    ahigh=invtan(uhi)[1]
    vlo=4*pi/9*(1-uhi*(pihi/2-alow))
    vhi=4*pihi/9*(1-ulo*(pi/2-ahigh))
    gr=(4*pi/3-r*vhi)/9
    assert gr>0 and 0<vlo<vhi
    def rhs(v):
        return 3*v*v*H(0,0)+v*(2*H(0,2)+H(1,1))+H(2,2)
    cap=max(rhs(vlo),rhs(vhi))
    upper=L+G*(amax-8*d/j)
    assert L>0 and upper>0
    lower=(amin*gr-cost0-cap)/upper
    print('tau',t,'OU rate',r,'m lower x 1e6 (floor)',show(lower))
    return lower
data=[
    ('-.075','.08','0.05 -0.63027 0.25089 -1.07255 -1.78183 0.90804'),
    ('.25','.08','0.14875 -1.65619 1.13169 -0.80605 0.03214 0.53855'),
    ('.25','.6','0.26274 -1.48255 1.90221 -0.38618 -1.45293 1.47136'),
    ('1','.6','0.13147 -4.12128 0.82532 -0.36557 -0.07321 0.82194')]
for t,r,c in data:
    bound=gram(Q(t),Q(r),list(map(Q,c.split())))
    assert bound>F(3,200)
print('PASS asymptotic lower m > 0.015 by affine interpolation on [-.075,1].')

