"""Reversible fourth moment for the camera B antisymmetric three-leg observable."""
from cubic import *
from math import comb,factorial,prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'weakdual'/'spectrum'))
from conditional_gate import gate
n=(3,6,12)
def sig(k,i):
    a=alpha[i]
    return sqrt(2*h*sum(a**(2*j) for j in range(k)))
def D(i,k):
    j,l=i-1,(i+1)%3
    return c[i]-c[j]*alpha[l]**k-c[l]*alpha[j]**k
def gaussian(k):
    P=[(D(i,k)*sig(k,i))**2/(q[i-1]*q[(i+1)%3]) for i in J]
    B=[(c[i]*sig(k,i-1)*sig(k,(i+1)%3))**2/q[i] for i in J]
    p,b=sum(P),sum(B)
    p2=2*p*p+2*sum(x*x for x in P)
    b2=b*b+sum(x*x for x in B)
    A4=3*p2/4
    B4=3*b2/2
    dia=A4+6*sqrt(A4*B4)+B4
    tot=dia/12+7*(p+b)**2/48
    for i in J:
        j,l=i-1,(i+1)%3
        t=P[i];s=B[j]+B[l];g=P[j]+P[l]+B[i]
        non=((p+b)**2+g*g)/4
        add=(2*t*t+s*s+2*t*s)/4+(sqrt(P[j]*B[l])+sqrt(P[l]*B[j]))**2/2
        tot+=(1/R(n[i])-1/R(12))*(non+add)
    # Drop orbit averaging before the eighth moment.
    diag8=(R(105*24**2)/16)**(1/R(8))*sqrt(p)
    diag8+=(R(35*24**3)/128)**(1/R(8))*sum(sqrt(u) for u in B)
    return tot,diag8**8
@lru_cache(None)
def mu(p):return R(factorial(p//2))**(1/R(p))
def dual(seq,r,hit):
    a=sum(comb(4,k)*r**(4-k)*seq[k-1][0] for k in range(1,5))
    b=sum(comb(4,k)*seq[k-1][1] for k in range(1,5))
    return a+sqrt(hit*b)
def coeff(i,j,p,r,hit):
    seq=[]
    for k in range(1,5):
        def u(t):return (mu(t)**2*sig(k,j)/sqrt(R(q[i])))**t
        seq.append((u(p),u(2*p)))
    return dual(seq,r,hit)**(1/R(p))
def peak(r,hit,verbose=True):
    L=dual([gaussian(k) for k in range(1,5)],r,hit)**R('.25')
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
    total=L+initial+drift+cross+pair
    if verbose:print('skeleton, initial defect, C, C-eta, C-C, total',*[float(x.b) for x in (L,initial,drift,cross,pair,total)])
    return total
def prices():
    return min(peak(r,4*hit).b for r,hit in [gate(str(y),i,str(t),False) for y,i,t in [(4.8,225,2.5),(5,235,2.4),(5.2,245,2.3),(5.4,250,2.2)]])
if __name__=='__main__':
    for k in range(1,5):print('accepted',k,*[float(x.b) for x in gaussian(k)])
    l=prices()
    print('edge L4, total L4^2',l,l*l/2)
