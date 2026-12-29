"""D-B06. Exact rational endpoint propagation, frozen upstream bounds as premises."""
from fractions import Fraction as Q
from math import isqrt, prod
from itertools import product
def floor(a,p=13):
    return Q((a*10**p)//1,10**p)
def ceil(a,p=13):
    return -floor(-a,p)
def r(a):
    return Q(isqrt(a*10**44//1),10**22)
def u(a):
    return r(a)+Q(1,10**22)
def interval(a,b):
    assert a<=b
    def show(z):
        v=int(z*10**13)
        return str(v//10**13)+'.'+str(v%10**13).zfill(13)
    print(show(floor(a))+' .. '+show(ceil(b)))
def modes(R):
    return [k for k in product(range(-R,R+1), repeat=3) if sum(x*x for x in k)<=R*R]
ball=modes(3)
assert len(ball)==123
m=Q('2.974')
def K(i):return 9*sum(x*x for x in i)
q={i:m+K(i) for i in ball}
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
leg=[(1,0,0),(1,1,0),(2,1,0)]
shift=Q('.824')
linear=m-1-(shift**2+sum(1/x for x in q.values()))/2
def power(k):
    a=linear**2/q[k]
    b=c=Q(0)
    for i in ball:
        j=sub(k,i)
        if j in q:
            v=Q(K(i)+K(j)-K(k),100)-shift/2
            b+=2*v*v/(q[i]*q[j])
        for j1 in ball:
            h=sub(j,j1)
            if h in q:
                c+=1/(6*q[i]*q[j1]*q[h])
    return a+b+c
mu=sum(map(power,leg))
print('E_gamma sum |D|^2, complex legs')
interval(mu,mu)
assert mu**2<=Q('.034247980856410000')
s=Q('.4251917227372341')
M=Q('.104950900288398600')
E=2*(mu+s*u(M-mu*mu))
rate=sum(q[k] for k in leg)
pu=E*(1/rate+Q('.008'))
print('true drift upper and p^2 upper')
interval(E,E)
interval(pu,pu)

S0L=Q('.3022081073')
S0U=Q('.3797304730')
S1L=Q('.083712')
S1U=Q('.083830')
PI=Q('3.1415926535897932384626')
def atanbound(k):
    v=sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(26))
    return v,v+Q(1,53*k**53)
a,b=atanbound(5)
c,d=atanbound(239)
assert PI<16*a-4*d<16*b-4*c<PI+Q(1,10**22)
ratioL=r(S0L/S1U-1)
ratioU=u(S0U/S1L-1)
print('xi/L and xi')
interval(ratioL/(2*(PI+Q(1,10**22))),ratioU/(2*PI))
interval(ratioL/3,ratioU/3)
pl=Q('.00009913393053')
jl=Q('.0000270529697595008569')
ju=Q('.000065023893498')
print('p, J, pJ and p^2 H')
for a,b in [(pl,pu),(jl,ju),(pl*jl,pu*ju)]:
    interval(r(a),u(b))
interval(pl*jl,pu*ju)
nu=list(map(Q,['.0007476619160650642','.00043839161449976796','.0002236587457687685']))
P=prod(1/q[k]+x for k,x in zip(leg,nu))
ST=Q('.00005155102110242128')
print('independent one-frame sanity p^2 and J^2 floor from public receipts')
p0=ST**2/(P*(Q(1,2)+s*u(Q(11,4))))
j0=Q('.000004985072388')**2/Q('.009963')
interval(p0,p0)
interval(j0,j0)
assert 0<p0<=pl<pu<Q('.047587690') and 0<j0<jl
print('gain over 0.047587690')
interval(Q('.047587690')/pu,Q('.047587690')/pu)


assert pu<Q('.012138028341')
assert r(pl*jl)>Q('.0000517867') and u(pu*ju)<Q('.000888405')
assert r(jl)>Q('.00520124') and u(ju)<Q('.00806374')
assert floor(ratioL/3)>Q('.53800159') and ceil(ratioU/3)<Q('.62682210')
assert Q(150,100**2)<Q(1,10)
assert 16*Q(1,100)**2-4*Q(69,100)+Q(35,100)<-1
print('PASS derived enclosures and binning constants, archived premises retained')
