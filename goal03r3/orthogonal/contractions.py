"""Conditional second matrix and the dt-dyadic fourth moment, no sampling."""
from accepted import *
import passive as M
from passive import C

def context(k):
    P=[(D(i,k)*sig(k,i))**2/(q[i-1]*q[(i+1)%3]) for i in J]
    B=[(c[i]*sig(k,i-1)*sig(k,(i+1)%3))**2/q[i] for i in J]
    p,b=sum(P),sum(B)
    p2=2*p*p+2*sum(x*x for x in P)
    b2=b*b+sum(x*x for x in B)
    pb=p*b+sum(P[i]*(b-B[i]) for i in J)
    diagonal=(p2+2*pb+b2)/48
    common=sum((1/R(n[i])-1/R(12))*P[i]**2 for i in J)/4
    return sqrt(diagonal+common),sqrt(p2+2*pb+b2)/2

def addenda(r,hit):
    det=max(abs(sum(c[i]*(alpha[i]**k-(alpha[i-1]*alpha[(i+1)%3])**k) for i in J)).b for k in range(1,5))
    initial=det*sqrt(R(8)/prod(q))
    drift=cross=pair=R(0)
    for i in J:
        j,l=i-1,(i+1)%3
        w=R(q[j]*q[l])
        t=max(abs(D(i,k)).b for k in range(1,5))
        drift+=t*4*h*min((cubic(i,p)*mu(s)**2/sqrt(w)).b for p,s in ((8,8),(12,6)))
        for u,v in ((j,l),(l,j)):
            cross+=c[i]*4*h*min((cubic(u%3,p)*coeff(i,v,s,r,hit)).b for p,s in ((8,8),(12,6)))
        pair+=c[i]*(4*h)**2*cubic(j%3,12)*cubic(l,12)*mu(12)/sqrt(R(q[i]))
    return initial+drift+cross+pair

def matrix(r,hit):
    u=sum(comb(4,k)*r**(4-k)*context(k)[0] for k in range(1,5))
    v=sqrt(sqrt(hit*sum(comb(4,k)*gaussian(k)[1] for k in range(1,5))))
    return (sqrt(u+v)+addenda(r,hit))**2
def costs():
    for y,i,t in [(4.2,195,2.8),(4.4,205,2.7),(4.6,215,2.6),(4.8,225,2.5),(5,235,2.4),(5.2,245,2.3),(5.4,250,2.2)]:
        r,hit=gate(str(y),i,str(t),False)
        yield r,4*hit
def price(silent=False):
    rows=[]
    for r,t in costs():
        v=matrix(r,t)
        rows.append(v.b)
        if not silent:print('r,prob,HS',*[float(x.b) for x in (r,t,v)])
    f=prices()
    a=min(rows)
    mid=(f**4+a*a)/4
    total=(1+sqrt(R(2)))*sqrt(mid)/4
    if not silent:print('edge fourth RMS, HS, two-edge RMS, whole RMS',*[float(x.b) for x in (f*f,a,sqrt(mid),total)])
    return total.b
if __name__=='__main__':price()
