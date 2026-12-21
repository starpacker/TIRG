"""A=3 time errors. Exact rational arithmetic for the original 18-node construction."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb,factorial as fac,isqrt,prod,ceil
from pathlib import Path
import json,sys
root=Path(__file__).resolve().parent
folder=root.parent
sys.path.insert(0,str(folder/'density_next'))
import endpoint as z
def load(p):return json.loads((folder/p).read_bytes())
h=F(1,250)
assert z.h==h
legs=z.legs
def q(i):return F(z.q(i),1000)
D=10**48
def up(x):return F(ceil(x*D),D)
def sqrtup(x):
    y=F(x)*D*D
    n=isqrt(ceil(y))
    return F(n+int(n*n<y),D)
@cache
def rootup(x,p):
    y=x*D**p
    a,b=0,D
    while b**p<y:b*=2
    while b-a>1:
        m=(a+b)//2
        if m**p>=y:b=m
        else:a=m
    return F(b,D)
def expup(x):
    assert 0<=x<=1
    return up(sum(x**j/fac(j)for j in range(21))+3*x**21/fac(21))
def fixed(x,d):
    n=ceil(x*10**d)
    return str(n//10**d)+'.'+str(n%10**d).zfill(d)
def display(v,d=48):return [fixed(t,d)for t in v]
def vector(k=10):return [F(0)]*k
def add(*X):return [sum(v)for v in zip(*X,strict=True)]
def times(a,X):return [a*t for t in X]
def sumprod(A,B):return sum(a*b for a,b in zip(A,B,strict=True))
M0=load('density_time_guard/vertex.json')
M=[[F(t,M0['scale'])for t in r[:8]]for r in M0['matrix'][:10]]
def op(j,b,a):
    if j in (1,2,3):return M[b][a]if b<=2*j+1 else F(0)
    low=b<=5 and (a<=5 or b<=3)
    if j==4:return M[b][a]if low else F(0)
    if j==-4:return M[b][a]if not low else F(0)
    assert j==5
    return M[b][a]
def force(j,V):
    assert not any(V[8:])
    return [up(sum(op(j,b,a)*v for a,v in enumerate(V[:8])))for b in range(10)]
def homogeneous(Y,L):
    p=[F(1)]+[F(0)]*L
    for x in Y:
        for i in range(1,L+1):p[i]+=x*p[i-1]
    return p[L]
def interp(j,X):
    assert j==len(X)-1 and 0<=j<=4
    t=max(X)
    c=1-F(j,19-j)
    assert c>0 and t*c<=F(19,2)
    k=18-j-3
    return t**3*homogeneous(X,k)/(comb(k+j,j)*fac(18-j)*comb(36,18)*(1+c*t/19)**9)
def gauss(t,j):
    return sum(comb(36,r)*fac(j)//fac(j-r)*t**(36-r)for r in range(j+1))/(37*comb(36,18)**2*fac(36))
def envelope(end,E):
    paths={(1,):sqrtup(1/q(end))}
    result=[]
    for j in range(5):
        I=vector();Z=vector();Y=vector()
        if j:paths={p+(b,):v*op(j,b,p[-1])for p,v in paths.items()for b in range(1,8)if op(j,b,p[-1])}
        for p,v in paths.items():
            # Exact Hermite order path, frequencies bounded separately.
            X=[4*h*q(end)]+[4*h*F('83.974')*r for r in p[1:]]
            m=v*(4*h)**j/fac(j)
            I[p[-1]]+=m*interp(j,X)
            if j:Z[p[-1]]+=m*j*gauss(max(X),j-1)
            if j==4:Y[p[-1]]+=m*gauss(max(max(X),4*h*sum(q(i)for i in E)),j)
        I,Z,Y=([up(x)for x in A]for A in (I,Z,Y))
        node=add(Z,times(4*h,force(j,rms)))if j else Z
        rms=[up(x)for x in add(node,times(sqrtup(F(1,37)),I))]
        result.append(dict(interp=I,gauss=Z,end_quad=Y,node=node,rms=rms))
    return result
@cache
def point(t):
    assert t in (1,2,3)
    x=F(t,2)-1
    P=[F(1),x]
    for j in range(1,18):P.append(((2*j+1)*x*P[j]-j*P[j-1])/(j+1))
    return abs(P[18]),sqrtup(sum((2*j+1)*p*p for j,p in enumerate(P[:-1])))
def moment(X,slots):
    for a in slots:
        assert X[-1]==0
        v=vector()
        for j,x in enumerate(X[:-1]):
            if j>1:v[j-1]+=x*sqrtup(j/q(a))
            v[j+1]+=x*sqrtup((j+1)/q(a))
        X=[up(t)for t in v]
    return X
inputs=load('density_multiplier_t/inputs.json')
def scalar(i,p):
    return F(inputs['moments'][str(tuple(sorted(map(abs,i))))][str(p)])
@cache
def price(i,R,B,T):
    @cache
    def norm(p):
        out=[]
        for l in ([24,32,48]if R else[24]):
            y=1/p-F(len(R),l)
            assert 0<y<=F(1,2)
            v=sqrtup(sum(x*x*(1/y-1)**n for n,x in enumerate(B)))
            growth=expup(2*F('40.497')*h*T/p)
            X=prod(rootup(F(fac(l//2))/q(a)**(l//2),l)for a in R)
            out.append(up(X*v*growth))
        return min(out)
    return [norm(F(2)),norm(F(4)),min(scalar(i,d)*norm(F(2*d,d-2))for d in (6,8,10,12,16))]
def record(E,X):
    out=defaultdict(lambda:[vector(3)for _ in range(3)])
    V=X[4]['rms']
    count=0
    for T,w in z.weights().items():
        H=max(T)
        e=[(i,t)for i,t in zip(legs,T)if t<H]
        if Counter(i for i,t in e)!=Counter(E):continue
        count+=1
        b=max(t for i,t in e)
        assert set(t for i,t in e)<=set([0,b])
        for u,(i,t)in enumerate(e):
            j=legs.index(i)
            s=e[:u]+e[u+1:]
            R=tuple(a for a,r in s)
            def pay(k,a,Y,R=(),dt=0):
                amount=times(a*abs(w)*10**6,price(i,tuple(sorted(R)),tuple(Y),dt))
                out[k][j]=add(out[k][j],amount)
            # Continuous L2 in the last lag before the single late coordinate.
            A=sqrtup(F(4*((H-t)**3-(b-t)**3),3))
            pay('tail',A,force(-4,X[3]['rms']),R,H-t)
            pay('latest',A,force(5,V),R,H-t)
            B=sqrtup(F(4*(H-b)))
            pay('end_continuous',B/h,moment(V,R))
            pay('end_gauss',(H-b)/h,moment(X[4]['end_quad'],R))
            if b and not t:
                l0,l1=point(H-b)
                V0=add(times(l0,X[4]['interp']),times(l1,X[4]['node']))
                pay('end_fixed',b/h,moment(V0,R))
                slot=tuple(g for g,r in s if not r)
                Y=moment(V0,[g for g,r in s if r])
                pay('middle',F(b*b,2),force(5,Y),slot,b)
    assert count==15
    return out
def charges(W):
    cert=load('density_mark_center/camera_checked.json')
    N=F(cert['N_camera']);sig=F(cert['sigma'])
    hodge=load('hodge_force/checked.json')
    T0=F(hodge['i_(D-U) H']['total_energy_upper'])
    tau=sqrtup(T0+sig*sqrtup(F(inputs['variance'])))
    A,T,G=zip(*W)
    d=(6,24,12)
    xi=[4*(q(i)-F('2.974'))/q(i)**2 for i in legs[:3]]
    p=sqrtup(N*sum(a*a/(n*x)for a,n,x in zip(A,d,xi)))
    t=tau*sqrtup(sum((a*a+sig*y*y)/n for a,y,n in zip(A,T,d)))/2
    g=(sum(a*scalar(i,2)for a,i in zip(A,legs[:3]))+sig*sum(G))/2
    return dict(matrix=[display(r,24)for r in W],fees=display((p,t,g),24),total=fixed(p+t+g,24))
def generate():
    terms=defaultdict(lambda:[vector(3)for _ in range(3)])
    data={}
    for name,k in (('ddc',0),('dac',2)):
        E=legs[:k]+legs[k+1:]
        X=envelope(legs[k],E)
        data[name]=[{key:display(v)for key,v in vals.items()}for vals in X]
        for label,A in record(E,X).items():
            terms[label]=[add(a,b)for a,b in zip(terms[label],A)]
    net=[add(*rows)for rows in zip(*terms.values())]
    return dict(time=data,prices={k:charges(v)for k,v in terms.items()},all=charges(net))
if __name__=='__main__':
    report=generate()
    dest=root/'checked.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(report,fp,indent=1);fp.write('\n')
    else:assert report==json.loads(dest.read_bytes())
    print(report['all'])
