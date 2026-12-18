"""Uniform rejection floor for actual 123 coordinates and all linear drive strengths |s|<=1."""
from mpmath import iv
from itertools import product
iv.dps=46
R=iv.mpf
sq=iv.sqrt
q=[1+9*k for z in product(range(-3,4),repeat=3) if (k:=sum(v*v for v in z))<=9]
n=len(q)
h=R('.001')
s=2*h
B=n*s
C=sum(q)*s
T2=sum(i*i for i in q)
T3=sum(i**3 for i in q)
T4=sum(i**4 for i in q)
Z=s*T2
E=sq(sum(1/R(i) for i in q))
assert n==123 and T2==408471 and E<R('2.05')
def lower(M1,M2):
    assert M1>0 and M2>M1**2
    return M1**2/M2*(1-iv.exp(-M2/M1))
def origin():
    mu=h*Z/4+h*C*B/4-B*B/8
    v=h**4*Z-2*h**3*C+h*h*B
    c=h*h*C-h*B
    delta=h*h*sq(R(3*T2))*B+sq(n*(B*v+2*c*c))
    beta=R('0.5')*(h**4*T4+2*h*h*(h*h*T3*B+T2*c)+delta*delta)
    floor=lower(mu,mu*mu+beta)
    print('origin P mean, nonlinear variance upper, r floor',mu.a,beta.b,floor.a)
    assert floor>R('.178781')
def radial(u):
    u=R(u)
    G=sq(R(82))*u+E**2*u**3/6
    f=R('.02')*sq(R(n))*u**2
    d=sq(R(n))*h*(G+f)
    y=E*u+d
    L1=h*(Z-G*G)/4-((y+E*u)*d**3+6*B*y*d+3*B*B)/24
    M=sq(R(82))*u+82*h*(G+f)
    M6=d**6+15*B*d**4+45*B*B*d*d+15*B**3
    M8=d**8+28*B*d**6+210*B**2*d**4+420*B**3*d*d+105*B**4
    L2=h/4*(sq((Z+M*M)**2+2*s*s*T4+4*s*(82*M)**2)+G*G)+(sq(M8)+2*u*sq(M6))/24
    floor=lower(L1,L2**2) if L1>0 else R(0)
    print('sqrt(Q) radius',float(u.b),'lower M1, upper L2, r floor',*[float(v) for v in (L1.a,L2.b,floor.a)])
    return floor
if __name__=='__main__':
    assert __debug__
    print('n,tr Q²,tr Q³,tr Q⁴',n,T2,T3,T4)
    origin()
    for x in ('.01','.1','.25','.5','1','1.5','2'):radial(x)
