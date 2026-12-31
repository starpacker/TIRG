"""Delayed marking, feedback and thermal bounds. Rational arithmetic only."""
from fractions import Fraction as F
from math import isqrt

def root(x,n=2):
    assert x>=0
    if n==4:
        return root(root(x))
    return F(1+isqrt((x.numerator*10**22)//x.denominator),10**11)

def expup(x):
    assert 0<=x<=2
    s=t=F(1)
    for i in range(1,24):
        t=t*x/i
        s+=t
    return s+t/9

C=F(1200)
b=F('1.2')
l=F('1.25')
g=F('.935')
kw=F('.00666')
knots=[(0,0),(1,4729),(2,9151),(3,13343),(5,21175),(8,31842),
       (12,44527),(20,66085),(30,88006),(45,113809),(65,139326),
       (90,161735),(120,179381),(160,192688),(210,199046),(270,199046)]
def cap():
    rates=[]
    for (m,a),(n,z) in zip(knots,knots[1:]):
        slope=F(z-a,(n-m)*2000)
        for i in range(m,n):
            left=F(a,10**6)+slope*F(i-m,500)
            gamma=slope+2*b*(left+slope/500)
            assert 0 <= gamma <= F('2.5')
            D2=2*kw*C*C*left**3/l
            d=F(isqrt((D2.numerator*10**20)//D2.denominator),10**10)
            assert d*d<=D2
            A=4-gamma
            rates.append(max([4/A-1]+[
                4/(A+(2-F(2*j+1,32))*d)-F(j*(j+1),32**2)
                for j in range(32)]))
    assert len(rates)==270
    # Constant final value is covered by last interval with slope zero.
    for i in range(268,-1,-1):
        rates[i]=max(rates[i],rates[i+1])
    prev=F(0)
    cost=F(0)
    for i,rate in enumerate(rates):
        c=min(F(1),F('1.001')/g*(expup(2*b*F(i+1,500))-1)/(2*b))
        assert c>=prev
        rateup=F(1+(rate.numerator*10**10)//rate.denominator,10**10)
        cost+=rateup*(c-prev)
        prev=c
    assert prev==1
    return 1-cost

qmin=cap()
print('retained fraction >',qmin.numerator*10**7//qmin.denominator/1e7)
q=F('.744')
h=F('.012')
T=F('.062')
H=h+T
assert qmin > q+F('1.001')/g*(expup(2*b*T/C)-1)/(2*b)
kd=F('.00932')
K=F('1.701')
m2=F('1.071')
e=F('1.0002')
ech=expup(2*b*H/C)
assert ech/g < m2 and ech < e**2
s=F('.103')
tau=s*F('.99')
X,G,U,M=map(F,['17.36','.522','9910','1.90'])
assert K <= X*(1-4*s)/6
assert K <= G*min(9*r-F('.5832')/tau*r*r for r in (1,1-s))
assert K <= U*(s-tau)/6
assert K <= M*(1-s)
assert F('.624')**2 > 4*F('.0972')
assert F('.39') > 4*F('.0972')
Fisher=1/l+4*M
E0=F(230)
Y=F('.0056')
assert 4*ech*(1+H*root(m2)/C)**2/(g*2*kd) <= E0
assert 4*m2*ech*h*h*Fisher/g <= Y
assert (F('4.2')+b/C*root(F(160)))*36 < 160
st=F('.12')
tx=(1-4*st)/6
ta=(st-F('.0648'))/6
assert F('.5')*(1-st*F('.59'))+b*h/C*m2 < F('.465')
assert F('.39')**2 > F(5,33)
f1,f2,w2=F(4,11),F(2,9),F(49,40)
eps=F('.001')
delta=F('.70')
eta=F('.298')
assert (1-delta)/e-eps > eta
assert F('.837')**2 > F('.7')
assert 8*(F('1.72')*delta-1) > (F('1.72')-F('.5'))**2
N=360
lim=F('.836')
def blend(m,v):
    return root(m*E0*4*M,4)*root((v+1/(4*l*M))/2)+root(160*H*v/C,4)
def move(u,v,mart,x,z):
    d1=root(z*((root(F('2.32')*G)+v*F('.181')*9*root(G))**2+
               mart*u*M+(F('.181')*v*F('.624'))**2*U)/(C*q))
    Qj=(u*X*x/(4*eps*C)+root(F('14.1')*G*u)*blend(F('1.001'),z)**2)/eta
    d2=root(u*X*x/C*Qj)/(6*q)
    r=e*d1
    return ((1+2*eps)*r+eps+eps**2+4*r*r)/2+F('1.72')*e*d2
worst=0
for i in range(N):
    x=F(i+1,N)
    gm=1-F(i,N)
    Y=F('.0056')*(1/l+4*M*gm)/Fisher
    loss=(F('.837')+root(m2))*(e-1+move(h,h,18,x,gm)+move(T/2,T*F('.578'),2,x,gm))
    loss+=9*root(m2)*h*f1*F('.39')
    Q=h*f2*(X*x/(4*eps*C)+root(F('3.55')*G/T)*blend(F(3),gm)**2)
    Q0=(root(Q)+root(3*h*f2*Y/C))**2
    T1=(root(X*x)+root(F('8.01')*Y))*root(w2/(2*F('4.18')*h*C*q))
    T2=root(F('.465')*(Q0/(36*tx*q)+F('.39')*F('.334')*h*f2/ta))
    worst=max(worst,T1+T2+loss)
    assert T1+T2+loss < lim, (i,float(T1+T2+loss))
print("overlap upper bound below",(worst.numerator*10**6//worst.denominator+1)/1e6)
print("PASS; C <",C,"for 0 <= beta <=", b/C)
