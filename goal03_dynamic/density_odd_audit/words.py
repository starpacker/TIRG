"""Independent all-word audit. No import of the momentum, transfer or Hodge code."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement, product
from math import factorial as fac,ceil,prod
from functools import cache
import json

path=Path(__file__).resolve().parent
def load(p):
    return json.loads((path.parent/(p+'.json')).read_bytes())

def check(out,name):
    f=path/(name+'.json')
    if f.exists():
        assert json.loads(f.read_bytes())==out
    else:
        with f.open('x',encoding='ascii')as w:
            json.dump(out,w,indent=2)
            w.write('\n')

def up(x,n=21):
    assert x>=0
    t=ceil(x*10**n)
    return f'{t//10**n}.{t%10**n:0{n}d}'

def neg(z):return tuple(-t for t in z)
def sub(x,y):return tuple(a-b for a,b in zip(x,y))

O=(0,0,0)
camera=((1,0,0),(-1,-1,0),(1,2,0))
visible=set(camera)|set(map(neg,camera))
K={z:9*sum(v*v for v in z) for z in product(range(-3,4),repeat=3)if sum(v*v for v in z)<=9}
q={z:F(1487,500)+u for z,u in K.items()}
a=F(103,125)
trace=sum(1/y for y in q.values())
bias=sum(F(v,50)/q[z] for z,v in K.items())-a*(1+trace/2)-a**3/6
e1=q[O]-1-(a*a+trace)/2
@cache
def h(i,k):
    j=sub(k,i)
    if j not in K or i not in K:return F()
    return (q[i]-q[k])/(25*(q[i]+q[j]+q[k]))

@cache
def C2(i,j,k):
    # Input momenta i,j, output k. Norms suffice, so signs are immaterial.
    return F(K[i]+K[j]-K[k],100)-a/2-(
        q[i]*(q[i]-q[k])+q[j]*(q[j]-q[k]))/(50*(q[i]+q[j]+q[k]))

@cache
def avg(Q,S):
    # Integral of exp(-[(1-t)Q+tS]/250). Independent recurrence of Taylor moments.
    x=Q/250;y=S/250
    assert max(x,y)<2
    b=t=F(1)
    for n in range(1,33):
        t=y*t+x**n
        b+=(-1)**n*t/fac(n+1)
    v=F(ceil(b*10**16),10**16)
    assert b-t/fac(33)>v-F(1,10**16) and v<1
    return v

def primitive(k,weight):
    d={}
    for i in K:
        j=sub(k,i)
        if j not in K:continue
        u=q[i]*h(i,k)+q[j]*h(j,k)
        assert i not in visible or j not in visible
        if i in visible:continue
        assert j!=O
        m=u/q[i] if j in visible else h(i,k) if weight else u/(q[i]+q[j])
        d[i]=m*avg(q[k],q[i]+q[j])
    return d

@cache
def H(k):
    return {i:h(i,k)for i in K if sub(k,i)in K}

def linear(k,m):
    return bias*m[O]+2*sum(t*C2(k,sub(k,i),i)/q[sub(k,i)]for i,t in m.items())

def MC(k,V,m):
    n=len(V)
    if n==1:return linear(k,m)
    if n==2:
        return (e1*sum(m.get(i,0) for i in V)-sum(t/q[sub(k,i)]for i,t in m.items()))/2
    if n==3:
        S=F()
        for l,j in enumerate(V):
            i=sub(k,j)
            if i in m:S+=m[i]*C2(V[l-1],V[l-2],i)
        return S/3
    assert n==4
    return -sum((m.get(sub(k,j),F())for j in V),F())/24

def P(k,V):
    # Complete-slot Gaussian orthogonal projection. Repeated labels count separately.
    W=V+(neg(k),)
    T=F()
    for l,z in enumerate(W):
        y=neg(z)
        T+=q[z]*MC(y,W[:l]+W[l+1:],H(y))
    return T/sum(q[z]for z in W)

def words(k,n):
    for t in combinations_with_replacement(K,n-1):
        j=tuple(v-sum(w)for v,w in zip(k,zip(*t)))if t else k
        if j in K and (not t or j>=t[-1]):
            yield t+(j,)

def run():
    report={}
    ptab=load('density_odd_center/center')
    lag=[load('density_odd_center/lag'+str(i))for i in (0,1)]
    signed=[load('density_odd_center/signed'+str(i))for i in (0,1)]
    L=[Counter(),Counter()]
    for k in camera:
        key=str(K[k])
        M=[primitive(k,t)for t in range(2)]
        for t,m in enumerate(M):
            for i,v in m.items():
                j=sub(k,i)
                L[t][str(max(j,neg(j)))]+=2*v*v/q[j]
        E=[[F()for j in range(5)]for n in range(4)]
        counts=[0]*4
        for n in range(1,5):
            for V in words(k,n):
                counts[n-1]+=1
                p=P(k,V)
                y=avg(q[k],sum(q[i]for i in V))*p
                c=[MC(k,V,m)for m in M]
                if n==1:
                    assert p==F(ptab[key]['linear'])
                    for i in range(2):
                        assert c[i]==F(lag[i]['rows'][key]['linear'])
                        assert c[i]-y==F(signed[i]['rows'][key]['c'])
                    c=[F(),F()]
                    y=F()
                scale=F(fac(n)**2,prod(fac(x)for x in Counter(V).values()))/prod(q[i]for i in V)
                for j,x in enumerate([p,*c,c[0]-y,c[1]-y]):
                    E[n-1][j]+=scale*x*x
        masses=[up(sum(line))for line in zip(*E)]
        expected=[ptab[key]['mass']]+[x['rows'][key]['mass'] for x in lag+signed]
        assert masses==expected,(key,masses,expected)
        assert sum(counts)==ptab[key]['words']
        report[key]=dict(counts=counts,masses=masses)
    for t,row in enumerate(L):
        assert {k:up(v)for k,v in row.items()if v}==lag[t]['L']
    report['exp_coordinates']=[len(lag[i]['L'])for i in (0,1)]
    return report

if __name__=='__main__':
    out=run()
    check(out,'words')
    print(out)
