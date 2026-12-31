"""Joint dissipation, continuous delay weights and limits of the probe. Rational arithmetic only."""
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

C=F(1000)
b=F('1.25')
l=F(1)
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
q=F('.732')
h,T=F('.016'),F('.1')
H=h+T
print('retained fraction >',qmin.numerator*10**7//qmin.denominator/1e7)
assert qmin>q+F('1.001')/g*(expup(2*b*T/C)-1)/(2*b)
K=F('1.751')
m2=F('1.071')
e=F('1.001')
ech=expup(2*b*H/C)
assert ech/g<m2 and ech<e
s=F('.104')
X=6*K/(1-4*s)
G=K/min(9*r-F('.5832')/s*r*r for r in (1,1-s))
M=K/(1-s)
def dual(v):
    return 9/(1-v)+F('.5832')/(v-F('.0648'))
assert 4*ech*(1+H*root(m2)/C)**2/(g*2*F('.00932'))<230
assert (F('4.2')+b/C*root(F(160)))*36<160
st=F('.095')
energy=F('.473')
assert (1-st*F('.59'))/2+b*h/C*m2<energy
f1,f2,w2=F(4,11),F(2,9),F(49,40)
eps=F('.001')
# At the endpoint of complete loss, t in [0,1], use
# (1-t)^(3/2) >= 1 - 3t/2 and 2t^2 - 3t/2 + 1/3 > 0.
assert F(3,2)**2 < F(8,3)
N=90
worst=0
for i in range(N):
    x=F(i+1,N)
    for j in range(N-i):
        y=F(j+1,N)
        w=1-F(i+j,N)
        Fisher=1/l+4*M*w
        Y=4*m2*e*h*h*Fisher/g
        def blend(m):
            return root(230*m*Fisher,4)+root(160*H/C,4)
        def move(u,v,k):
            a=e*(root(F('2.32')*G*y)+F('.181')*v*root(dual(s)*K*y)
                 +root(k*u*M*w))/root_down_Cq
            Qj=e**2*u*X*x/(4*eps*C)+e*root(F('14.1')*G*y*u)*blend(F('1.001'))**2
            d=e*root(u*X*x*Qj/C)/(6*q)
            return (a+eps)/2+2*(a+eps)**2+2*d
        root_down_Cq=root(C*q)-F(1,10**11)
        assert 0<root_down_Cq and root_down_Cq**2<=C*q
        loss=e-1+move(h,h,18)+move(T/2,T*F('.578'),8)
        Q=h*f2*(X*x/(4*eps*C)+root(F('3.55')*G*y/T)*blend(F(3))**2)
        Q0=(root(Q)+root(3*h*f2*Y/C))**2
        T1=(root(X*x)+root(F('8.01')*Y))*root(w2/(2*F('4.18')*h*C*q))
        T2=root(energy*(Q0/(6*(1-4*st)*q)+dual(st)*F('.334')*h*f2))
        rhs=T1+T2+(F('.837')+root(m2))*loss+b/C*root(m2)*h*f1
        worst=max(worst,rhs)
        assert rhs<F('.836'),(i,j,float(rhs))
print('overlap upper bound below',(worst.numerator*10**6//worst.denominator+1)/1e6)
print('PASS; C <',C,'for 0 <= beta <=',b/C)

# PROBE_LIMIT_ZH: obstruction for the separated-cost point test only.
assert F('.763')**2 < F('.5832')
assert (3+F('.763'))**2 > 15*F('.9352')
assert (1-F(1,4)*F(3,5))/2==F('.425')
for d,upper in [(15,F('.091511')),(9,F('.152518'))]:
    bound=F(3,2)**2*F('4.2')*F('.7408')/(12*F('.425')*d)
    assert bound<upper<F('.15625')<F('.234')
print("PASS; the separated-cost point test cannot cover either deep candidate")
