"""Exact harmonic coefficients and certified Haar quadrature on a hidden shift orbit."""
from pathlib import Path
import sys
from math import factorial
from fractions import Fraction as Q
from mpmath import iv,mp
iv.dps=43
mp.dps=70
R=iv.mpf
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'characteristic'))
import ray as H
def real(x):
    t=Q(x)
    return R(t.numerator)/t.denominator
def data(x):
    a=H.conv(x,x)
    mu=H.add(x,H.scale(H.add(H.kin(x),H.scale(H.conv(a,x,True),Q(1,6))),-H.h))
    F=H.add(*(H.conv(t,t,True) for t in [{k:(-3*k[j]*b,3*k[j]*a) for k,(a,b) in x.items()} for j in range(3)]))
    return H.energy(x,a),mu,F,H.h*H.g*H.g*H.dot(F,F)/4
def cross(x,y,u,v):
    # u+v<x,R(theta)y>. Pair physical signed modes exactly.
    b=[Q(u)]+[Q(0)]*6
    for k,(r,t) in x.items():
        if k not in y:continue
        a,c=y[k];j=k[2]
        if j==0:b[0]+=v*(a*r+c*t)
        elif j>0:
            b[2*j-1]+=2*v*(a*r+c*t)
            b[2*j]+=2*v*(a*t-c*r)
    return b
def darc(x,y,m,t):
    return cross(x,y,m-(H.dot(x,x)+H.dot(y,y))/(4*H.h)+t,1/(2*H.h))
def arc():
    x,w,_=H.fixture(1,Q(46,25))
    V,m,f,A=data(x)
    y=H.add(m,w)
    W,n,g,B=data(y)
    anchor=H.dot(w,w)/(4*H.h)
    d=darc(m,y,0,anchor)
    r=darc(x,n,V-W,anchor)
    assert sum(d[::2][1:],Q(0))!=0 and d[0]+sum(d[1::2])==0
    s=cross(f,y,-H.g*H.dot(f,m)/2,H.g/2)
    t=cross(x,g,-H.g*H.dot(g,n)/2,H.g/2)
    return x,y,(d,r,s,t),A,B,anchor
def leg(t,n):
    a,b=1,t
    for i in range(2,n+1):a,b=b,((2*i-1)*t*b-(i-1)*a)/i
    return b,n*(t*b-a)/(t*t-1)
def rule(n):
    nodes,_=mp.gauss_quadrature(n,'legendre')
    pairs=[]
    for j in range(n):
        k=int(mp.floor(nodes[j]*10**40))
        a,b=Q(k,10**40),Q(k+1,10**40)
        assert -1<a<b<1 and leg(a,n)[0]*leg(b,n)[0]<0
        t=R([real(a).a,real(b).b])
        if pairs:assert t>pairs[-1][0]
        z=1/((1-t*t)*leg(t,n)[1]**2)
        assert z>0
        pairs.append((t,z))
    assert 1 in sum(w for x,w in pairs)
    return pairs
def angles(t):
    c=iv.cos(t);s=iv.sin(t)
    return (R(1),c,s,2*c*c-1,2*s*c,c*(4*c*c-3),s*(4*c*c-1))
def dot(p,x):return sum(u*v for u,v in zip(p,x))
def recenter(p,x):
    A=[];B=[]
    for j in (1,3,5):
        c,s=x[j:j+2]
        a,b=p[j:j+2]
        A.append(a*c+b*s)
        B.append(b*c-a*s)
    return p[0]+sum(A),list(zip(A,B))
def wide(t,pars):
    a=R(0)
    for (u,v),(c,s) in zip(t,pars):a+=abs(u)*c+abs(v)*s
    return a.b
def transform(t,pars):
    return [recenter(q,t) for q in pars]
def branch(t,D,T):
    # Positive and negative sign responses, plus reverse and geometric means.
    d,r,s,v=[dot(k,t) for k in D]
    F,G=iv.exp(s),iv.exp(v)
    e=iv.exp(d)
    a=e if T==1 else iv.exp(r)
    return e,e*F,e/F,a,a*F,a/F,a*G,a/G,a*iv.sqrt(F*G),a/iv.sqrt(F*G)
def certify(pol,A,B):
    assert A<Q(15,2) and B<Q(15,2)
    # Sign is by d-r. Treat its tiny ambiguous cells with a separate bound.
    coeff=[[real(x) for x in p] for p in pol]
    d,r,s,t=coeff
    e=[u-v for u,v in zip(d,r)]
    C=coeff+[e]
    n=16
    nodes=rule(n)
    cap=R(5)
    terms=[R(0) for _ in range(10)]
    radius=R(0)
    pending=[(Q(0),Q(1))]
    kept=omitted=mixed=0
    table={}
    while pending:
        center,half=pending.pop()
        m=iv.pi*real(center)
        h=iv.pi*real(half)
        if half not in table:
            def powers(y):
                out=[]
                for j in (1,2,3):
                    a=iv.exp(y*j)
                    out.append(((a+1/a)/2-1,(a-1/a)/2))
                return out
            table[half]=powers(h),powers(cap*h)
        narrow,broad=table[half]
        cur=transform(angles(m),C)
        spread=[wide(k,narrow) for b,k in cur]
        top=cur[0][0]+spread[0]
        M=max((abs(cur[i][0])+spread[i]).b for i in (2,3))
        if top+M<-53:
            radius+=real(half)*iv.exp(top+M)
            omitted+=1;continue
        q=cur[-1][0]
        sign=1 if q+spread[-1]<0 else -1 if q-spread[-1]>0 else 0
        if sign==0 and half<=Q(1,2**58):
            radius+=real(half)*iv.exp(top+M)
            mixed+=1;continue
        expbound=max((cur[i][0]+wide(cur[i][1],broad)).b for i in (0,1))
        expbound+=max((abs(cur[i][0])+wide(cur[i][1],broad)).b for i in (2,3))
        if sign==0 or expbound>10:
            pending.extend([(center-half/2,half/2),(center+half/2,half/2)])
            continue
        kept+=1
        radius+=real(half)*2*iv.exp(expbound)/(cap**(2*n)*(1-1/cap))
        for y,z in nodes:
            f=branch(angles(m+h*y),coeff,sign)
            w=real(half)*z
            for i,x in enumerate(f):terms[i]+=w*x
    err=radius.b
    assert err<R('1e-13')
    res=[t+R([-1,1])*err for t in terms]
    # Uniform estimate only for translating the uncut physical response to T210.
    J=max((sum(abs(x) for x in p)).b for p in coeff[2:])
    tail=iv.exp(J)*J**211/factorial(211)
    print('cells kept, invisible, sign unresolved, uniform integral error',kept,omitted,mixed,err)
    print('max score bound and pointwise Taylor error',J,tail.b)
    assert tail<R('1e-150')
    return res,tail.b
def main():
    assert __debug__
    x,y,pol,A,B,t=arc()
    print('A, A_reverse, anchor',real(A),real(B),real(t))
    result,tail=certify(pol,A,B)
    z,gp,gm,u,ap,am,bp,bm,mp_,mm=result
    assert min(result)>0 and z>u
    print('angular interval data')
    for s,p in zip('z g+ g- u a+ a- b+ b- m+ m-'.split(),result):
        print(s,p)
    print('reference conditional acceptance',u/z)
    print('hidden sign loss on accepted and rejected marks')
    for g,a in ((gp,ap),(gm,am)):
        T=R([-1,1])*tail*z
        print('forward accepted/T210',(a+T)*iv.exp(-real(A))/z)
        print('forward rejected/T210',(g-a+T)*iv.exp(-real(A))/z)
    k=((u/z)*iv.log(ap*am/u**2)+(1-u/z)*iv.log((gp-ap)*(gm-am)/(z-u)**2))/2
    print('hidden passive-vs-drive Jensen gain',k)
    assert k>0
    for a,b,m in ((ap,bp,mp_),(am,bm,mm)):
        gain=(iv.sqrt(a*b)-m)*iv.exp(-real((A+B)/2))/z
        print('accepted directional affinity gain per orbit',gain)
        assert gain>0
if __name__=='__main__':main()
