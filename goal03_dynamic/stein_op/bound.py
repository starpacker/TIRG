"""Conditional Gaussian matrix Laplace bound for ||sqrt(I+M)-I||_op.
No trajectories, no random inputs. Real fields in the signed Fourier basis."""
import os,sys
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stein_cv'))
from verify import (C,R,K,m,q,o,S,F,ell,d,base,orbit,pairs,neg,add,e1,prices,Counter,json)
from math import isqrt,ceil
import numpy as np
assert __debug__
size=Counter(map(orbit,S))
reps=sorted(size)
D=len(reps)
inside=set(S)
outside=sorted(set(map(orbit,pairs))-inside)
n_ext=len(pairs)-len(S)
n_total=len(S)+len(S)**2+len(pairs)-1
assert D==10 and n_total<17000
up=lambda x:np.nextafter(x,np.inf)
dn=lambda x:np.nextafter(x,-np.inf)
def ub(x):
    t=np.nextafter(float(x),np.inf)
    assert F(float(t))>=x
    return t

def usqrt(x):
    assert x.min()>=0
    t=up(up(np.sqrt(x)))
    assert (dn(t*t)>=x).all()
    return t

def tail(x):
    """Upper e^(-x) by repeated squaring, argument clamped from above."""
    assert x.min()>=0
    y=np.minimum(x,300.)
    v=up(1/dn(1+y/2**18))
    for _ in range(18):v=up(v*v)
    return v

def add_up(seq):
    it=iter(seq)
    z=next(it)
    for a in it:z=up(z+a)
    return z

def times(c,x):
    assert x.min()>=0 and c>=0
    return up(ub(c)*x)

def gram(i,j):
    k=add(i,j)
    return (ell(k)*C(i,j)**2 if k!=o else F())/q(j)

def aux(i,j):
    return ell(o)*R(i,j)/q(j)

def vert(k,i,j):
    assert add(i,j)==k
    l=(C(i,j)*(base(k)-d(i,j))+C(k,j)*(base(i)-d(k,neg(j))))/2
    s=(ell(k)*C(k,o)*C(i,j) if k!=o else 0)+(ell(i)*C(i,o)*C(k,j) if i!=o else 0)
    return l,s

def data():
    columns={}
    for k in set(map(orbit,pairs)):
        # An unconditional output Gram block is a rank-one perturbation
        # of a diagonal matrix (or just diagonal at k=0).
        assert (sum(gram(i,j) for i,j in pairs[k])
                +max(aux(i,j) for i,j in pairs[k]))<F('.034')
    assert (F('.081')/3+F('.185'))**2<F(1,18)
    for k in reps:
        a0=gram(k,o)+aux(k,o)
        a=sum(gram(k,j)+aux(k,j) for j in S if j!=o)
        w=sum(aux(k,j) for j in S if j!=o)
        t=a+a0+e1/q(k)
        assert a+a0<F('.034') and t>0
        l0=vert(k,k,o)[0]
        row=[Counter() for _ in range(5)]
        for i,j in pairs[k]:
            if j==o:continue
            u=orbit(i)
            l,s=vert(k,i,j)
            row[0][u]+=l*l/q(j)
            row[1][u]+=2*l*s/q(j)
            row[2][u]+=s*s/(m*q(j))
            row[3][u]+=gram(i,j)
            row[4][u]=max(row[4][u],aux(i,j))
        assert sum(row[0].values())+l0*l0/m<F('.0065')
        columns[k]=a0,l0,t,a,w,row
    ext=Counter()
    for k in outside:
        row=Counter()
        for i,j in pairs[k]:
            assert j!=o
            row[orbit(i)]+=gram(i,j)+aux(i,j)
        for i,t in row.items():ext[i]=max(ext[i],t)
    return columns,ext


# z is the unit-variance real zero mode. All endpoints exactly dyadic.
dz=1/16
left=np.arange(-224,224,dtype=float)[None,:]*dz
right=left+dz
u=np.r_[np.arange(1,129)/256,np.arange(65,129)/128,np.arange(33,73)/32][:,None]
assert u[-1,0]==2.25
unit=10**36
lower=F(isqrt(int(unit**2/m)),unit)
higher=lower+F(1,unit)
assert lower**2<=1/m<=higher**2

def linear(l,z):
    # Upper envelope of l*z/sqrt(m) at an exact dyadic endpoint.
    return up(np.where(z>=0,ub(max(l*lower,l*higher)), -ub(max(-l*lower,-l*higher)))*z)

def prep(k,col):
    a0,l0,t,a,w,(e,f,g,v,b)=col
    def diag(z):return up(up(linear(l0,z)+times(a0,z*z))+ub(-t))
    plus=np.maximum(diag(left),diag(right))
    minus=up(up(ub(t)+np.maximum(linear(-l0,left),linear(-l0,right)))
             +up(ub(-a0)*np.minimum(left*left,right*right)))
    def piece(i,z):return up(up(ub(e[i])+linear(f[i],z))+times(g[i],z*z))
    G=[np.maximum(piece(i,left),piece(i,right)) for i in reps]
    assert min(x.min() for x in G)>=0
    return plus,minus,G,a,w,v,b


def evaluate(raw,ext,positive):
    # A bad denominator disables that whole cell. A fixed dummy value keeps the
    # vectorized evaluation finite. Disabled cells are always charged probability 1.
    Z=up(u*u)
    level=dn(2*u+(dn(u*u) if positive else -Z))
    margins=[dn(level-(raw[k][0] if positive else raw[k][1])) for k in reps]
    mi=np.minimum.reduce(margins)
    bad=mi<1e-5
    inv=[up(1/np.maximum(a,1e-5)) for a in margins]
    def combine(v):return add_up(times(v[i],x) for i,x in zip(reps,inv))
    def maxcol(v):return np.maximum.reduce([times(v[i],x) for i,x in zip(reps,inv)])
    eig=[]
    if positive:
        beta=combine(ext)
        eig.append((n_ext,beta))
        tau=maxcol({i:ell(o)*R(i,(0,0,1))/q((0,0,1)) for i in reps})
        trace=add_up(times(size[k]*raw[k][4],x) for k,x in zip(reps,inv))
    for k,x in zip(reps,inv):
        _,_,G,a,w,v,b=raw[k]
        L=up(x*add_up(up(c*y) for c,y in zip(G,inv)))
        if not positive:
            eig.append((size[k],L))
            continue
        A=up(times(a,x)+L)
        B=up(combine(v)+maxcol(b))
        # Cauchy on the off-diagonal variance block gives norm^2 <= L B.
        diff=up(np.abs(A-B))
        s=usqrt(up(up(diff*diff)+up(4*up(L*B))))
        top=up(up(A+B)+s)/2
        eig.append((size[k],top))
        eig.append((size[k],B))
    vmax=np.maximum.reduce([v for n,v in eig])
    if positive:vmax=np.maximum(vmax,tau)
    theta=np.minimum(1.14/vmax,220.)
    bad=bad|(theta<6)
    t2=up(theta*theta)/2
    def contribution(v):
        t=dn(theta-up(t2*v))
        assert (t>=0).all()
        return tail(t)
    total=add_up(up(n*contribution(v)) for n,v in eig)
    if positive:
        leftover=up(up(trace*t2)*contribution(tau))
        total=up(total+leftover)
    return np.where(bad,1.,np.minimum(1.,up(ub(F('1.02'))*total)))


def integrate(prob):
    # Upper Gaussian mass from the peak on each dyadic cell; missing two tails.
    z2=np.minimum(left*left,right*right)
    density=times(F('0.399'),tail(z2/2))
    masses=up(dz*density)
    v=up(prob*masses)
    total=add_up(v.T)
    outside=up(2*tail(np.array([98.])))[0]
    vals=np.minimum(up(total+outside),1.)
    return [F(1)]+[F(float(x)) for x in vals]


def far(p):
    # For u>=2.25, P(||N||>u) <= n_total exp(-9 u(u+2)).
    a=F(9,4)
    z=9*a*(a+2)
    h=18*(a+1)-(p-1)/a
    assert h>0
    # e > 2.718 and z>86.
    assert z>86
    return F(n_total*p,1)*a**(p-1)/h/F('2.718')**86


def outward(y,p):
    d=10**9
    z=int(float(y)**(1/p)*d)
    while z**p*y.denominator<y.numerator*d**p:z+=1
    return f'{z//d}.{z%d:09d}'


def run():
    assert all(prices(i)[5]>F('.29') for i in reps)
    columns,ext=data()
    raw={i:prep(i,v) for i,v in columns.items()}
    plus=integrate(evaluate(raw,ext,True))
    minus=integrate(evaluate(raw,ext,False))
    knots=[F(0)]+[F(float(x)) for x in u[:,0]]
    result={}
    for p in range(2,29,2):
        h=[b**p-a**p for a,b in zip(knots,knots[1:])]
        x=sum(d*v for d,v in zip(h,plus))+far(p)
        y=sum(d*v for d,v,a in zip(h,minus,knots) if a<F('.462'))
        both=sum(d*min(F(1),s+(t if a<F('.462') else 0))
                 for d,s,t,a in zip(h,plus,minus,knots))+far(p)
        result[p]=dict(op=outward(both,p),positive=outward(x,p),negative=outward(y,p))
    return dict(order=result,cells=[len(knots)-1,left.size],dimension=n_total,
                outside_shells=n_ext,lower_coercivity='.29',new_samples=0)


if __name__=='__main__':print(json.dumps(run(),indent=1))
