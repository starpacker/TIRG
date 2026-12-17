"""Conditional use of bridge second/fourth moments for the original stopped contrast."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import reverse as old, columns as co
from reverse import R,rr,iv,sq
from conditional_gate import gate

def prod(a,b):
    return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k)
            for k in range(len(a)+len(b)-1)]
def sqpoly(a):return prod(a,a)
def m(poly,mu):
    assert len(poly)<=len(mu)*2
    return sum(max(R(0),a.b)*mu[i] for i,a in enumerate(poly[::2]))

@lru_cache(None)
def moments(n):
    t,_,low,high,v3,d=co.vars0(n)
    a=1-t/2
    _,gauss=co.st.gaussian(n=n)
    corr=curvature()
    mu=[R(1),co.calc()[n][5],co.calc()[n][6],
        (gauss[6]+corr*sq(gauss[12])).b,co.moments('2.3',n)[3].b]
    return t,a,d,mu
@lru_cache(None)
def curvature():return co.st.curvature()
@lru_cache(None)
def pieces(n):
    t,a,d,mu=moments(n)
    out=[]
    for c in [R(0),R('.75'),R(1)]:
        # chi is the degree-two polynomial in the odd scalar u, approximating rho-1
        chi=[c*(t*t/8-t/2),a,c*a/2]
        B=[chi[0]+1,*chi[1:]]
        diff=[(1-c)*(t*t/8-t/2),R(0),(1-c)*a/2,R(1)/6,R(1)/24]
        delta=d+sq(m(sqpoly(diff),mu))
        chi2=sqpoly(chi);B2=sqpoly(B)
        out.append((chi2,B2,delta.b))
    return out
def conditional(n,z,v,lag):
    mu=moments(n)[-1]
    rates=[]
    for chi2,B2,delta in pieces(n):
        P=[x+(z**lag-1)*y for x,y in zip(chi2,B2)]
        k=sq(sq(m(sqpoly(P),mu)))
        rates.append((k.b,(sq(z**lag)*(v+delta)).b))
    return rates

def static(d,e,o):
    z=iv.exp(rr(d)/32)
    ae,ao=old.capped(d,e,o)
    charge=R(0)
    for j,r,H,K in old.costs():
        for n in range(48,64,4):
            i=n+r+1
            v=sq(64*(z**i-1)/(z-1)*(ae**2+ao**2))
            cheap=K/R('.69')**R('.25')
            price=min((k*cheap+w*H).b for k,w in conditional(i,z,v,j-r-1))
            charge+=price
    return charge.b

def joint2(a2,a4,T='57.4',B='49.07',p=26):
    # Bound E A² B² for any coupling preserving the stated marginals.
    r=R(p)/4
    x=R(T)**2
    tail=R(B)**(2*r)*(r-1)**(r-1)/(x**(r-1)*r**r)
    return x*a2**2+tail*a4**2

def pricegate(A2,A4,verbose):
    core=joint2(A2,A4)
    add=A4**2*R('57.82')**2
    upper,prev=R(0),R(0)
    hit=R(1)
    table=[('4.0',185,'2.9'),('4.2',195,'2.8'),('4.4',205,'2.7'),
            ('4.6',215,'2.6'),('4.8',225,'2.5'),('5',235,'2.4'),('5.2',245,'2.3'),('5.4',250,'2.2')]
    for y,n,t in [*table,(None,None,None)]:
        v,p=gate(y,n,t,False) if y else (R(1),R(0))
        assert prev<v and p<hit
        upper+=(v-prev)*min(core.b,(add*hit**(R(11)/24)).b)
        if verbose:print('gate',y,n,t,*[float(u.b) for u in (v,p,upper)])
        hit=p;prev=v
    return sq(upper)
@lru_cache(None)
def mart_constant(verbose=False):
    lag2=mean2=hp2=bad=R(0)
    a2=R('.021594');a4=R('.103204')
    for j in range(1,4):
        for r in range(j):
            ell=j-r-1
            w=R(3-r)/14
            C=[old.leg(k,j,r)[0] for k in range(3)]
            d2=list(map(R,('.313569','.280129','.205248')))
            d4=list(map(R,('.474314','.455066','.435090')))
            H2=sq(sum((x*y)**2 for x,y in zip(C,d2))/12)
            H4=sq(sum((x*y)**2 for x,y in zip(C,d4))/12)
            hb=sq(min((H4*R('39.15'))**2,joint2(H2,H4,'50'))/3)/1000
            W=sq(H2**2/500+hb**2)
            M=hb+sq(R('.002')/3)*R('.008767')**R('.25')*H4
            move=sq(ell*W**2+ell*(ell-1)*W*M)
            lag2+=w*(move+hb)**2
            mean2+=w*(ell*M+hb)**2
            hp2+=w*H2**2
            bad+=w*(H4*(R('1.5')*ell+R('.348')))**2
    gatepart=pricegate(a2,a4,verbose)
    grad=a2**2+lag2+2*a2*min(sq(lag2).b,sq(mean2).b)
    total=sq(grad/500+(2*hp2+(gatepart+sq(bad))**2)/10**6)
    if verbose:
        print('lag, conditional lag, gradient RMS, H2, gated leading and extra costs, new m',
              *map(lambda x:float(x.b),(sq(lag2),sq(mean2),sq(grad),sq(hp2),gatepart,sq(bad),total)))
    return total.b
