from oracle import *
from itertools import permutations
def overlap(a,b):assert max(a[0],b[0])<=min(a[1],b[1]),(a,b)
h=Q(1,250)
tests=[]
def record(name,I):
    tests.append({"test":name,"interval":[outward_decimal(I[0]),outward_decimal(I[1],upper=True)],"width":outward_decimal(I[1]-I[0],48,True)})
for d in [0,1,2,15]:
    L=Q(167,2)*33
    I=kernel([L]*(d+1));e=exp_neg(h*L,128)
    overlap(I,tuple(z*h**d/factorial(d) for z in e)); record(f"coincident d={d}",I)
# Two distinct rates: d=1 exact elementary divided difference.
a,b=Q(17,2),Q(55)
ea,eb=exp_neg(h*a,128),exp_neg(h*b,128)
I=kernel([a,b])
overlap(I,((ea[0]-eb[1])/(b-a),(ea[1]-eb[0])/(b-a)));record("two distinct elementary",I)
# Double lower rate: integral exp(-a*h)∫_0^h(h-t)exp(-(b-a)t)dt
# = exp(-a*h)*(h/c-(1-exp(-c*h))/c^2)
c=b-a; ec=exp_neg(h*c,128)
l=h/c-(1-ec[0])/c**2;u=h/c-(1-ec[1])/c**2
for rr in set(permutations([a,a,b])):
    I=kernel(rr);assert I==kernel([a,a,b]);overlap(I,(ea[0]*l,ea[1]*u))
record("two distinct, one repeated elementary + permutations",I)
rates=[Q(0),Q(1,4),Q(1,4),Q(167,2)*33,Q(7)]
I=kernel(rates)
for r in set(permutations(rates)):assert kernel(r)==I
record("all 60 distinct permutations, extreme envelope",I)
# Near overlap 10^-60: exact elementary integral requires many more exp terms
# to resolve cancellation in independent formula (oracle does not).
a=Q(1234,17);b=a+Q(1,10**60); ea,eb=exp_neg(h*a,220),exp_neg(h*b,220)
I=kernel([a,b])
overlap(I,((ea[0]-eb[1])/(b-a),(ea[1]-eb[0])/(b-a)))
assert I[1]-I[0]<Q(1,10**90)
record("near-coincidence gap 1e-60",I)
# Cancellation across permutation, exact after grouping.
rows=[{"rates":["2","3","2"],"amplitude":"1000000000000000000000000000000"},{"rates":["2","2","3"],"amplitude":"-1000000000000000000000000000000"},{"rates":["2","2","3"],"amplitude":"-1"}]
J,n=interval_sum(rows); I=kernel([Q(2),Q(2),Q(3)])
assert n==1 and J==(-I[1],-I[0]) and J[1]<0
record("signed aggregate exact multiset cancel",J)
# Rational normalization tail bound from board.
x=Q(167,2)*33*h; t=x**65/factorial(65)/(1-x/66)
assert t<Q(82,10**25)
print(json.dumps({"status":"PASS","num_cases":len(tests),"normalized_tail_bound":outward_decimal(t,40,True),"tests":tests},indent=2))
