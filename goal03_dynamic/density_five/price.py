"""All terminal roots at the same early reads enter one common signed Gram."""
from pathlib import Path
from math import factorial,prod,isqrt,ceil
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import cache
import sys,json
import numpy as np
basepath=Path(__file__).resolve().parent
sys.path.insert(0,str(basepath.parent/'density_high'))
from summary import rate_bounds,read,out,mark
assert __debug__
K=[11974,47974,20974]
mom={11974:(1,0,0),47974:(1,2,0),20974:(-1,-1,0)}
ms=F('2.974')
factor={1:15/ms**2,3:10/ms,5:F(1)}
grid=10**28
def up(x):return F(ceil(x*grid),grid)
def root(x,k=2):
    assert x>=0
    if not x:return F()
    s=ceil(x*grid**k)
    if k==2:return F(isqrt(s-1)+1,grid)
    v=1<<((s.bit_length()+k-1)//k)
    while True:
        y=((k-1)*v+s//v**(k-1))//k
        if y>=v:break
        v=y
    if v**k<s:v+=1
    assert (v-1)**k<s<=v**k
    return F(v,grid)
@cache
def exp(x):
    assert 0<=x<=1
    r=F(1)
    for k in range(30,0,-1):r=1+r*x/k
    return up(r+F(3,factorial(31)))
@cache
def gain(i,early,a):
    # k = -(mark + early reads); only norms of k matter.
    k=tuple(sum(x)for x in zip(mom[i],*(mom[u]for u in early)))
    assert any(k) and 0<a<=F(1,2)
    lam=9*sum(map(abs,k))+ms*max(map(abs,k))
    return max(0,2*a*F('40.497')-a*(4*(1-a)-2*F('.68261479'))*lam)
@cache
def moment(block,l):
    # Exact product moments of independent circular modes on one frame.
    if not block:return F(1)
    p=l//len(block)
    assert p%2==0 and p*len(block)==l
    return root(prod(factorial(p*n//2)*F(1000,k)**(p*n//2)for k,n in Counter(block).items()),p)
@cache
def shifts(i,e,j,a,l):
    p=a-F(len(e),l)
    w=tuple(k for k,_ in e)
    x=F()
    v=F(1)
    t=j+1
    for r in sorted({t for k,t in e},reverse=True):
        x+=(t-r)*gain(i,w,p)
        t=r
        block=tuple(k for k,u in e if u==r)
        w=tuple(k for k,u in e if u<r)
        v*=moment(block,l)
        p+=F(len(block),l)
    assert p==a and not w
    x+=t*gain(i,(),a)
    return up(v*exp(x/250))
def matrices():
    z={}
    for row in read('density_five/matrices'):
        i,w=row['early']
        z[i,tuple(w)]=row
    return z
def norms(raw,rows):
    # Matrix entry x is in [g,g+1] times 1/table grid. Insert c_j/q_b first.
    L=10**27
    size=33
    X={tuple(key):(x,e) for key,x,e in rows}
    pp=[]
    for k,d,j,b in raw['cols']:
        y=factor[j]*(F(1000,b) if b else 1)*10**6
        x,e=X.get((k,d,j,b),([0]*size,0))
        mult=y*L/grid
        v=[z*mult.numerator//mult.denominator for z in x]
        eps=ceil(mult*e)+1 if e else 0
        pp.append((v,eps))
    assert all(tuple(k) in map(tuple,raw['cols'])for k,_,_ in rows)
    G=defaultdict(lambda:[0]*size)
    for n,i,j,g in raw['lower']:
        v,a=pp[i];w,b=pp[j]
        if not a or not b:continue
        r=G[n]
        m=1 if i==j else 2
        for l,(x,y) in enumerate(zip(v,w)):
            r[l]+=m*(g*x*y+abs(x*y)+(abs(g)+1)*(a*abs(y)+b*abs(x)+a*b))
    den=raw['grid']*L*L
    assert all(min(y)>=0 for y in G.values())
    return {n:[F(ceil(F(x*grid,den)),grid) for x in v]for n,v in G.items()}
def charge(A,p):
    T=[F() for i in range(33)]
    for n,v in A.items():
        m=(p-1)**n
        for j,x in enumerate(v):T[j]+=x*m
    return sum(root(x)for x in T)/33
def choose(A,i,e,j,options):
    # Only the final rational selection contributes.
    powers=range(12,117,4)if e else [12]
    pairs=[(a,x,l)for a,x in options for l in powers if a>F(len(e),l)]
    p=np.asarray([float(1/(a-F(len(e),l))) for a,x,l in pairs])
    R=np.array([[float(z) for z in A.get(n,[0]*33)] for n in range(max(A)+1)])
    norms0=np.sqrt((p[:,None]-1)**np.arange(len(R))@R).mean(axis=1)
    mult=np.asarray([float(x*shifts(i,e,j,a,l))for a,x,l in pairs])
    a,x,l=pairs[int(np.argmin(mult*norms0))]
    return up(x*shifts(i,e,j,a,l)*charge(A,1/(a-F(len(e),l)))),[str(a),l]
def run():
    v=read('density_five/packet')
    mats=matrices()
    assert v['grid']==grid and v['degree']==32
    U=read('density_propagate/checked')['U']
    units=[[F()for i in K]for _ in range(3)]
    report=[]
    for (i,w,j),rows in v['pieces']:
        e=tuple(map(tuple,w))
        r=K.index(i)
        raw=mats[i,tuple(z for z,t in e)]
        A=norms(raw,rows)
        opt=[[(F(1,2),F(1))],[(F(1,4),F(1))],[(F(1,2)-F(1,int(s)),F(b))for s,b in U[r].items()if int(s)>=6]]
        ans=[choose(A,i,e,j,x)for x in opt]
        for l,(f,d) in enumerate(ans):units[l][r]+=f
        report.append([[i,e,j],[[out(f),d]for f,d in ans]])
    return dict(unit='1e-6',units=[[out(z)for z in row]for row in units],pieces=report)
if __name__=='__main__':print(json.dumps(run(),indent=1))
