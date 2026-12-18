"""Static high moments using radial exponential changes of measure."""
from high import *
import diagram
from collections import Counter
from itertools import product
from math import comb,prod
def q(a):return R(a.numerator)/a.denominator if isinstance(a,F) else R(a)
@lru_cache(None)
def nonzero(j):
    if j==0:return R(1)
    assert j%2==0
    return q(diagram.price(j))*R('.004833')**(j//2)
@lru_cache(None)
def precision():
    return [9*sum(i*i for i in k)+R('1.6') for k in product(range(-3,4),repeat=3) if 0<sum(i*i for i in k)<=9]
@lru_cache(None)
def even0(j,t):
    assert j%2==0
    if j==0:return iv.sqrt(R('1.6')/(R('1.6')+2*q(t)))
    return even0(j-2,t)*(j-1)/(R('1.6')+2*q(t))
@lru_cache(None)
def weights(t):
    return [a+2*q(t) for a in precision()]
@lru_cache(None)
def trace(t,h):
    return sum((2/a)**h for a in weights(t))/2
@lru_cache(None)
def base(t):
    return iv.exp(6*(R('.3')+q(t))**2)*iv.sqrt(prod(u/v for u,v in zip(precision(),weights(t))))/R('.62632568')
@lru_cache(None)
def radial(j,l,t):
    # E exp(-t r) U_perp^j r^l/l! with the centered variance ratios absorbed.
    if not l:
        return (R('82.6')/(R('82.6')+2*q(t)))**(3*j//2)*nonzero(j)
    return sum((trace(t,i)+(3*j//2)*(2/(R('10.6')+2*q(t)))**i)*radial(j,l-i,t) for i in range(1,l+1))/l
@lru_cache(None)
def field(j,l,m):
    # Round upwards before multiplying positive integers.
    upper=min((base(t)*radial(j,l,t)*math.factorial(l)*even0(m,t)).b for t in [F(k,4) for k in range(6)])
    a=int((upper*S*(1+R('1e-25'))).b)+1
    assert R(a)/S>upper
    return a
def times(u,v):
    z=Counter()
    for (a,b,c),w in u.items():
        for (i,j,k),y in v.items():z[(a+i,b+j,c+k)]+=w*y
    return z
def add(*terms):
    r=Counter()
    for u,m in terms:
        for k,x in u.items():r[k]+=x*m
    return r
# All polynomials use positive integer coefficients with a common denominator.
d=10**6;S=10**38
P={(1,0,0):d,(0,0,1):168010,(0,1,1):31330,(0,0,3):8755}
P2=times(P,P)
A=add(({(0,0,0):1006300,(0,1,0):4360,(0,0,2):4360},24*d**3),(P2,12*d*d),(times(P2,P2),1))
B=add((P,6*d*d),(times(P2,P),1))
Aden=24*d**4
Bden=6*d**3
L={(0,1,0):4360,(0,0,2):4360}
V=times(P2,times(P2,P2))
err=add((times(L,L),576*d**6),(V,8*d*d),(times(V,P2),1))
errden=576*d**8
@lru_cache(None)
def poly(a,b):
    if b:return times(poly(a,b-1),B)
    if a:return times(poly(a-1,b),A)
    return {(0,0,0):1}
def mixed(a,b,extra=False):
    p=poly(a,b)
    den=Aden**a*Bden**b*S
    if extra:
        p=times(p,err)
        den*=errden
    assert not any((j+m)%2 for j,l,m in p.keys())
    return F(sum(field(j,l,m)*w for (j,l,m),w in p.items() if j%2==0),den)
CAP={8:['.001674','.000318','.000114','.000051','.005687'],
     10:['.002450','.000639','.000278','.000145','.000083','.005278']}
def prove():
    # Independently verify the extra lower inequality on the T4 scalar z.
    import warrant_fix
    count,K,q0,link,key,rows=warrant_fix.trialprice.coefficients()
    I,J,_=rows[48]
    T=0
    for k,n in link.items():
        t=J[key(*k)]
        assert t>=0
        T+=n*t*t/prod(q0[v] for v in k)
    z=I*I/q0[(0,0,0)]+6*T
    assert z>R('.02') and z<R('.03138')
    print('z interval',z)
    a=F(1)-F('.03138')/2
    assert a*a*F('1.04')>=1 and a*F('1.04')>=1
    assert F('.0063')<F('.02')/2-F('.03138')**2/8
    for n in [8,10]:
        row=[mixed(n-2-k,k,True) for k in range(0,n,2)]+[mixed(0,n)]
        print('degree',n,'row defects and last',*map(float,row))
        assert all(t<F(v) for t,v in zip(row,CAP[n]))
        print('certified caps',*CAP[n])
def sharpen(J):
    # J in order E6,E4O2,E2O4,O6
    out={6:list(map(F,J))}
    for n in (8,10):
        row=list(map(F,CAP[n]))
        nxt=[row[-1]]
        for j in reversed(range(len(row)-1)):
            nxt.insert(0,out[n-2][j]+F('1.04')*nxt[0]+row[j])
        out[n]=nxt
    return out
if __name__=='__main__':
    assert __debug__
    prove()
