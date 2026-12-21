"""Same-coupling mixed prices and weighted L3/L4 bounds for a single Fourier leg."""
from kernels import *
from math import ceil
up=graph.up
rt=graph.rt
delta=upstream.delta
out=graph.out
load=lambda p:json.loads((here.parent/(p+'.json')).read_bytes())
G=load('stein_perp/weighted')
V=load('stein_perp/checked')['bounds']
leg=load('stein_leg/checked')['TV2']
ranks=tuple(range(2,15,2))
weighted={}
pure={}
for R in ranks:
    W={1:upstream.energy[R]}
    W.update({int(j)+1:F(v['bound']) for j,v in G.get(str(R),{}).items()})
    if R>=4:W[2]=min(W[2],F(leg[str(R)]))
    weighted[R]=W
    A={0:upstream.radius[R],1:W[1]/9}
    for j,z in V.get(str(R),{}).get('steps',{}).items():
        A[int(j)]=min(F(z['value']),W[int(j)]/9)
    assert max(A)==max(W)==R//2
    pure[R]=A


@cache
def dircost(A,L):
    assert A>=0 and L>=0
    if not A or not L:return F(1)
    return up(F(A,A+L),F(A,2))*up(F(L,A+L),F(L,2))


@cache
def base_cost(A,B,R,grad):
    x=F(A+B,R)
    h=min(F(B,2),x) if grad else F()
    cand=[]
    if grad and h<x:
        return up(weighted[R][1],h)*up(pure[R][0],x-h)*dircost(A,B-2*h)
    tab=weighted[R] if grad else pure[R]
    # Allocate x across adjacent moment prices, retaining exact carrier powers.
    for i in tab:
        rem=F(B)-2*i*x
        if rem<0:continue
        cand.append(up(tab[i],x)*dircost(A,rem))
        if not rem or i+1 not in tab:continue
        top=min(x,rem/2)
        for f in {top,top/2}:
            cand.append(up(tab[i+1],f)*up(tab[i],x-f)*dircost(A,rem-2*f))
    return min(cand)


@cache
def displacement(A,B,R,theta):
    if A+B==0:
        assert not theta
        return F(1)
    h=min(F(B,2),F(A+B,R))
    assert 0<=theta<=2*h
    best=base_cost(A,B,R,True)*up(F(1,9),h-theta/2)
    if not theta:best=min(best,base_cost(A,B,R,False))
    return best


@cache
def Uterms(j):
    rows=[]
    for n in range(j+1):
        for i in range(2*n+1):
            for t in range(2*(j-n)+1):
                coeff=comb(j,n)*delta**(j-n)*comb(2*n,i)*comb(2*(j-n),t)
                rows.append((2*n-i,2*(j-n)-t,i,t,coeff))
    return rows


def adjacent(x):
    i=x//1
    return [(i,F(1))] if i==x else [(i,i+1-x),(i+1,x-i)]


@cache
def gauss(K,kind,f,theta,xi,w,inv,p):
    # E ( |G0|^xi ||Gperp||^w Z^(p/2) )^(1/inv), then take power inv.
    a,b0,op=f
    if not inv:
        v=graph.intensity(K,kind,f,theta,xi,w,inv)
        return None if v is None else up(v,F(p,2))
    step=2 if op and b0 else 1
    result=F(1)
    for j,u in adjacent(F(p,2)/(inv*step)):
        z=step*j
        if z>42:return None
        # Interpolate the two Gaussian monomial powers around the same target.
        for g,v in adjacent(F(xi,inv)):
            for l,r in adjacent(F(w,2*inv)):
                x=graph.gmoment(K,kind,f,theta,z,g,l)
                result*=up(x,inv*u*v*r)
    return result


@cache
def one(K,kind,f,xi,v,i,t,p):
    a,b0,op=f
    A=p*a+i
    B=p*b0+t
    vals=[]
    for R in ranks:
        if R<A+B:continue
        x=F(A+B,R)
        theta=2*x/p if b0 else F()
        g=gauss(K,kind,f,theta,xi,v,1-x,p)
        if g is not None:
            vals.append(displacement(A,B,R,p*theta)*g)
        if A+B==0:break
    assert vals,(K,kind,f,xi,v,i,t,p)
    weight=up(F(upstream.sized[K],2),F(p-2,2)) if op or b0==1 else 1
    return min(vals)*weight


def high(K,kind,p,j):
    f,d=upstream.bins(K,kind)
    keys=sorted({(a,b,int(h>0)) for a,b,c,h in [*f,*d]})
    val=F()
    for xi,v,i,t,c in Uterms(j):
        costs=[one(K,kind,u,xi,v,i,t,p) for u in keys]
        # Minkowski only inside each fixed weight monomial.
        val+=c*sum(up(x,F(1,p)) for x in costs)**p
    return out(val)


def report():
    result={}
    for k in [9,18,45]:
        result[k]={p:[high(k,'D',p,j) for j in range(6-p)] for p in [4,3]}
        print(k,result[k],file=sys.stderr,flush=True)
    return result


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
