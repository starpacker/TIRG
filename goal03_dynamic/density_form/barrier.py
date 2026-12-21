"""Exact lower witnesses, not estimates on the unknown invariant density."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import factorial as fac,lcm
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
m=F(2974,1000)
b=F(824,1000)
def q(k):return m+k
xyz={361*i+19*j+k:9*(i*i+j*j+k*k) for i,j,k in product(range(-3,4),repeat=3) if i*i+j*j+k*k<=9}
shell=Counter(xyz.values())
assert len(xyz)==123
S=sum(t/q(i) for i,t in shell.items())
G=sum(t*i/q(i) for i,t in shell.items())
e1=m-1-(S+b*b)/2
e0=G/50-b*(1+S/2)-b**3/6
D=lcm(*(q(i).numerator for i in shell))
P={x:int(D/q(k)) for x,k in xyz.items()}
assert all(w*q(xyz[x])==D for x,w in P.items())
phi=[Counter({0:1})]
for d in range(3):
    h=Counter()
    for x,w in P.items():
        for y,v in phi[-1].items():h[x+y]+=w*v
    phi.append(h)
assert all(sum(h.values())==sum(P.values())**d for d,h in enumerate(phi))
def rate(w):return sum(q(i) for i in w)
def coefficient(w):
    n=len(w)
    if n==1:return m*e0/2
    if n==2:return e1*rate(w)/4
    if n==3:return sum(q(i)*(F(sum(w)-2*i,100)-b/2) for i in w)/6
    assert n==4
    return -rate(w)/48

@cache
def block(n):
    # For ordered words of V_n only their shell tuple enters the coefficient.
    # Store the count and the total masses of the remaining edges by length.
    refs={(i,j) for i,j in product([3,4],repeat=2) if (n+i+j)%2==0}
    coeff=Counter()
    con={k:Counter() for k in refs}
    for u in product(xyz,repeat=n-1):
        y=-sum(u)
        if y not in xyz:continue
        x=u+(y,)
        key=tuple(sorted(xyz[k] for k in x))
        coeff[key]+=1
        for i,j in refs:
            k=(i+j-n)//2
            con[i,j][key]+=phi[k][sum(x[:i-k])]
    count=sum(coeff.values())
    assert count==[0,1,123,7009,599011][n]
    norm=energy=src=hn=F()
    cross=Counter()
    for w,cnt in coeff.items():
        rate0=rate(w)
        v=coefficient(w)
        z=F(fac(n))
        for k in w:z/=q(k)
        norm+=cnt*z
        energy+=cnt*z*rate0
        src+=cnt*z*v
        hn+=cnt*z*v*v/rate0
        for (i,j),codes in con.items():
            k=(i+j-n)//2
            mult=F(fac(i)*fac(j),fac(i-k)*fac(j-k)*fac(k))
            cross[i,j]+=mult*z*v*F(codes[w],D**k)
    if (3,4) in refs:assert cross[3,4]==cross[4,3]
    return norm,energy,src,hn,cross

def witness(alpha):
    c={3:-alpha,4:F(-1,48)}
    norm,energy,src=[sum(c[i]**j*block(i)[k] for i in c) for k,j in enumerate((2,2,1))]
    cross=sum(c[i]*c[j]*p for n in range(1,5) for (i,j),p in block(n)[4].items())
    t=2*src/(energy-cross)
    assert energy>0 and t>0 and energy*t*t==2*src*t+cross*t*t
    return dict(alpha=alpha,norm=norm,energy=energy,src=src,cross=cross,t=t,
                necessary=t*t*energy/(1+t*t*norm))

def weighted():
    # g=H^-1(V_3+V_4).  Eliminate all internal pairs incident to the
    # cubic vertex via the remaining single momentum p.  No interval fit.
    c=F(-1,48)
    n3=e3=z3=b33=b34=F()
    for p,k in xyz.items():
        B=C=W=F()
        for i,u in xyz.items():
            if p+i not in xyz:continue
            v=xyz[p+i]
            w=k,u,v
            a=coefficient(w)
            g=a/rate(w)
            h=1/(q(u)*q(v))
            B+=h*g
            C+=(q(u)+q(v))*h*g
            W+=h*a
            n3+=6*h*g*g/q(k)
            e3+=6*h*a*g/q(k)
            z3+=6*h*g/q(k)
        b33-=9*B*C/q(k)
        b34+=216*B*W/q(k)
    assert e3==block(3)[3]
    n4=c*c*block(4)[0]
    e4=block(4)[3]
    # V_2 is e1/2 times the sum of Wick squares of white coordinates.
    assert block(2)[4][3,3]==3*e1*block(3)[0]
    assert block(2)[4][4,4]==4*e1*block(4)[0]
    p1=8*coefficient((0,))*z3*c/m
    p2=e1*(3*n3+4*n4)
    p3=2*c*b34
    p4=b33+c*c*block(4)[4][4,4]
    norm=n3+n4
    energy=e3+e4
    cross=p1+p2+p3+p4
    t=2*energy/(energy-cross)
    t2=t*t
    assert t>0 and energy*t2==2*energy*t+cross*t2
    required=t2*energy/(1+t2*norm)
    assert required>m
    return dict(norm=norm,energy=energy,cross=cross,p1=p1,p2=p2,p3=p3,p4=p4,
                t=t,necessary=required)

def center():
    t=F(223,100)
    q1={k:F(i,100) for k,i in zip(sorted(shell),(774,1754,2684,3597,4506,5411,6317,8122,9024),strict=True)}
    def expectation(t,p):
        s=sum(n/p[k] for k,n in shell.items())-S
        g=sum(n*k/p[k] for k,n in shell.items())-G
        v=e0*m*t+e1*(m*(t*t+s)+g)
        v-=b/2*(m*(t**3+3*t*s)+2*t*g)
        v+=m*t*g/50
        v-=(m*(t**4+6*s*t*t+3*s*s)+3*g*(t*t+s))/6
        return v/2
    z=m*q1[0]*t*t/(2*(m+q1[0]))
    a4=1/sum((2*z)**n/fac(n) for n in range(32))
    for k,n in shell.items():a4*=(4*q(k)*q1[k]/(q(k)+q1[k])**2)**n
    a2=F(304,100000)
    assert a2*a2>=a4
    d=(m*m*t*t+sum(n*(q(k)-q1[k])**2/q1[k] for k,n in shell.items()))/4
    val=expectation(t,q1)
    tmp=expectation(t*q1[0]/(m+q1[0]),{k:(q(k)+q1[k])/2 for k in shell})
    ratio=(val-2*a2*tmp)/d
    assert tmp>0 and ratio>F(595,1000)
    return dict(affinity2_upper=a2,energy=d,value=val,overlap=tmp,ratio_lower=ratio)

def partial(beta):
    # Squared norm of h=2H^-1 V with and without the shifted resolvent.
    assert beta*m>1
    norm=cost=F()
    for n in range(1,5):
        coeff=Counter()
        for u in product(xyz,repeat=n-1):
            y=-sum(u)
            if y in xyz:coeff[tuple(sorted(xyz[k] for k in u+(y,)))]+=1
        for w,cnt in coeff.items():
            L=rate(w)
            z=cnt*fac(n)*(2*coefficient(w)/L)**2
            for k in w:z/=q(k)
            norm+=z
            cost+=z*(beta*L)/(beta*L-1)
    return norm,cost
