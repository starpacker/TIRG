from mpmath import iv
iv.dps=60
Q=iv.mpf
s=Q(8000);g=Q('.02');h=Q('.001')
a=Q('.45');b=Q('.72')
C0=(a**3+3*a*b*b)/6
Cf=(3*a*a*b+Q('1.5')*b**3)/6
F=81*b*b
G=iv.sqrt(C0**2+Cf**2)
assert G<Q('.22')
assert (a*a+b*b)>Q('.7') and (a*a+b*b)<1
out=3+(h*g*45)**2/(4*(h/48-h*g*700/s-Q('1.5')/s**2))
assert out/8<Q('.38')
eps=Q('1e-10')
gain=g/2*(F*(h*C0-Q('2.1')/s**2-Q('.07')*eps/s)-580*eps/s*h*Q('.23'))-h*g*g/4*43**2/s
print('out',out,'gain',gain,'margin',gain*s-out/8)
assert gain*s-out/8>Q('.05')
assert 246*iv.log(10**12)+123*iv.log(2*iv.pi)/2+iv.log(4)<10000
k=Q(10)**19
d=1-iv.exp(-s*s/(2*k))
t=2*(1-iv.exp(-(s*Q('1.09'))**2/(2*k)))/d-1
theta=iv.log(t+iv.sqrt(t*t-1))
print('theta',theta,'log budget',2*k*iv.log(8/d)+iv.log(8))
assert theta*k-(s*Q('1.10'))**6/64000>100
assert 2*k*iv.log(8/d)+iv.log(8)<Q('6.1e20')
