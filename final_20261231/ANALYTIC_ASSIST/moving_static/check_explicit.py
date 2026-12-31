"""Rational certificate for EXPLICIT_ZH. No physical integration or data."""
from fractions import Fraction as F
from math import isqrt, comb

S = 10**13


def root(q, n=2):
    """Outward rounding for a nonnegative square, cube, or fourth root."""
    assert q >= 0
    q = F(q)
    if n == 4:
        return root(root(q))
    if n == 2:
        z = isqrt((q.numerator*S*S)//q.denominator)
        return F(z+1, S)
    assert n == 3 and q < 100**3
    lo, hi = 0, 100*S
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**3*q.denominator >= S**3*q.numerator:
            hi = mid
        else:
            lo = mid
    return F(hi, S)


def ex(x):
    """Lower and upper bounds via the positive Taylor sum."""
    if x < 0:
        a,b = ex(-x)
        return 1/b, 1/a
    assert x <= 5
    a = t = F(1)
    for j in range(1, 41):
        t *= x/j
        a += t
    return a, a+t/5


def mult(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            out[i+j] += u*v
    return out


def add(*parts):
    out = [F(0)]*max(map(len,parts))
    for p in parts:
        for j,v in enumerate(p):
            out[j] += v
    return out


def upper(poly, val, mesh=40):
    """Bernstein coefficients after restriction to each mesh interval."""
    n = len(poly)-1
    for r in range(mesh):
        powers=[sum(poly[j]*F(comb(j,k)*r**(j-k),mesh**j)
                    for j in range(k,n+1)) for k in range(n+1)]
        for i in range(n+1):
            assert sum(powers[k]*F(comb(i,k),comb(n,k)) for k in range(i+1)) < val


# Spatial autocorrelation and its two dilations.
p = [1,0,F(-7,4),F(35,32),0,F(-7,64),0,F(3,512)]
p = list(map(F,p))
j = [a*2**i for i,a in enumerate(p)]
dj = [0]+j[1:]
upper([0]+j,F('.181'))
upper(mult(dj,dj)[2:],F('2.32'))
upper(add(mult(dj,dj), mult(j, [0]+[-2*a for a in p[1:]]))[2:],F('3.55'))
# The same polynomial at 1,sqrt(2),sqrt(3) controls aliasing.
def corr(n):
    return 1-F(7*n,4)+root(F(n))*(F(35*n,32)-F(7*n*n,64)+F(3*n**3,512))
assert F('1.001')*(1+6*corr(1)+12*corr(2)+8*corr(3)) < 3
assert F('.836')**2 < F(7,10)
assert F('.334') > F(1,3)

C=F(1800)
b=F('.3')
g=F('.935')
h=F('.006')
c=F('.11')
A=F('4.5')
l=F('1.3')
K=F('.801')
s=F('.065')
kd=F('.00932')
kw=F('.00666')
assert 6*F('.0972')/s < 9
assert (1-4*s)/72*(1-(3*s)**2/(1-3*s))**2 >= kd
assert (1-4*s)/72*(1-3*s)**2 >= kw
# max ((r-1)^3/(r^4(r+1)))^(1/3) occurs at r = 1+sqrt(3).
assert F('1.73205')**2 < 3 < F('1.73206')**2
assert F('1.73206')**3 < F('.293')**3*F('2.73205')**4*F('3.73205')
damp=ex(-c)[1]*(1+2*b*(1-ex((2*b-1)*(A-c))[0])/(1-2*b))
br=3*root(1/(2*kw),3)*F('.293')*root(l*C,3)/C*damp*(ex(2*b*c)[1]-1)/(2*b*c)/(4*c)
tr=c*F('1.001')*ex(2*b*c)[1]/g
q=F('.478')
qmin=1-ex(-A)[1]-(root(tr)+root(br))**2
assert qmin > q
print("mask lower bound exceeds",qmin.numerator*10**6//qmin.denominator/1e6)

m2=F('1.071')
ech=ex(2*b*h/C)[1]
assert ech/g < m2
s=F('.11')
tau=s*F('.975')
X,G,U,M=map(F,['8.59','.225','1750','.90'])
assert K <= X*(1-4*s)/6
assert K <= G*min(9*r-F('.5832')/tau*r*r for r in (1,1-s))
assert K <= U*(s-tau)/6
assert K <= M*(1-s)
assert F('.624')**2 > 4*F('.0972')
assert F('.39') > 4*F('.0972')
Fisher=1/l+4*M
E0=F(230)
Y=F('.00073')
assert 4*ech*(1+h*root(m2)/C)**2/(g*2*kd) <= E0
assert 4*m2*ech*h*h*Fisher/g <= Y
assert (F('4.2')+b/C*root(F(160)))*36 < 160
st=F('.087')
tx=(1-4*st)/6
ta=(st-F('.0648'))/6
assert F('.5')+b*h/C*m2 < F('.501')
f1,f2,f4,w2=F(4,11),F(2,9),F(1,8),F(49,40)
eps=F('.001')
N=300
lim=F('.836')
d1sq=((root(F('2.32')*G)+h*F('.181')*9*root(G))**2+18*h*M
      +(h*F('.181')*F('.624'))**2*U)/(C*q)
Zj4=root(F('1.001')*E0*Fisher,4)+root(160*h/C,4)
d2coeff=root(h*X/C)*root(h*C*q,4)*Zj4/(6*q)
worst=0
for i in range(N):
    x=F(i+1,N)
    gm=1-F(i,N)
    d1=root(d1sq*gm)
    d2=d2coeff*root(x)
    rr=F(1)
    for _ in range(9):
        rr=min(rr,d1*root(rr)+d2*root(rr,4))
    loss=(1+root(m2))*((1+2*eps)*(d1+d2)+eps+eps**2+rr)/2
    loss+=9*root(m2)*h*f1
    blend=(root(3*E0*4*M,4)*root((gm+1/(4*l*M))/2)
           +root(160*h*gm/C,4))
    Q=h*f2*X*x/(4*eps*C)+root(F('3.55')*G*h*f4)*blend**2
    Q0=(root(Q)+root(3*h*f2*Y/C))**2
    T1=(root(X*x)+root(F('8.01')*Y))*root(w2/(2*F('4.18')*h*C*q))
    T2=root(F('.501')*(Q0/(36*tx*q)+F('.39')*F('.334')*h*f2/ta))
    worst=max(worst,T1+T2+loss)
    assert T1+T2+loss < lim, (i,float(T1+T2+loss))
print("overlap upper bound below",(worst.numerator*10**6//worst.denominator+1)/1e6)
print("PASS; C <",C,"for 0 <= beta <=", b/C)
