"""Smaller stops from the SAME 81 angular confidence events as 132.

No old conditional-radius table is reused at a changed strike.
"""
from pathlib import Path
import sys,csv
from math import factorial
from mpmath import iv
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research132'))
from cone import upper,low
iv.dps=50
R=iv.mpf

def angles():
    with open(root/'research132/counts.csv') as f:
        raw=list(csv.reader(f))
    assert [int(r[0]) for r in raw]==list(range(100,181))
    u=[upper(int(k),guess) for _,k,guess in raw]
    z=R('4.06')
    assert low(z)>u[38]
    # Above the 1.38 cone, the elementary 132 angle suffices.
    # (3.5*7^2)^2 < 300*100 implies no contribution below radius 7.
    levels=list(range(100,181))+list(range(182,231,2))+list(range(235,351,5))
    out=[(R(1),R(1))]
    radius=7
    c=R(radius)**2/2
    den=iv.exp(-c)*sum(c**i/factorial(i) for i in range(61))
    for i,m in zip(levels,levels[1:]):
        p=u[min(i,180)-100]
        if i>=138:
            x=z+R(radius)*(i-138)/700
            p=min(p.b,(iv.exp(-x*x/2)/(x*iv.sqrt(2*iv.pi)*den)).b)
        out.append((R(m)/100,p))
    return out

def radial(sigma,b):
    # U~chi^2(123), E(a U^2-b)_+, 214 half-integer upper gamma.
    a=R('1e-7')*sigma**2
    u=iv.sqrt(b/a)/2
    er=R([(1/(u+R('.5'))).a,(1/u).b])
    term=R(2)
    v=er
    for j in range(61):
        v+=term
        term*=2*u/(2*j+3)
    extra=term*(1+2*u/125)
    return iv.exp(-u)*iv.sqrt(u/iv.pi)*(a*123*125*(v+extra)-b*v)

def short():
    data=angles()
    out={}
    for k in range(300,400,5):
        b=R(k)/10**5
        values=[radial(a,b) for a,_ in data]
        cost=64*(values[0]+sum(p*(y-x) for (_,p),x,y in zip(data[1:],values,values[1:])))
        m=int(float(cost.b)*1.e36)
        m+=max(2,m//10**12)
        assert 0<cost<R(m)/10**36
        out[k]=m
    return out
if __name__=='__main__':
    for k,x in short().items():print(k,x,sep=',')
