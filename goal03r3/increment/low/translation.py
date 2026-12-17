"""Weighted translation gap, exact Gaussian active traces, and the proposal displacement."""
from drift import *
from charge import W,shift,norm,lagpair,detail,single
from matched import gnorm,xnorm,comb,fact
from itertools import product
from math import prod
from functools import lru_cache
K={v:1+9*sum(x*x for x in v) for v in product(range(-3,4),repeat=3) if sum(x*x for x in v)<=9}
seen=[(1,0,0),(1,1,0),(2,1,0)]
assert len(K)==123 and [K[x] for x in seen]==list(q)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
rho=[max(F(abs(dot(k,x)),K[x]*dot(k,k)) for x in K) for k in seen]

@lru_cache(None)
def traces(i):
    # Trace over all signed Fourier modes of the real-part quadratic.
    k=seen[i]
    nxt={x:[] for x in K}
    for x in K:
        for s in (-1,1):
            y=tuple(a+s*b for a,b in zip(x,k))
            if y in K:
                nxt[x].append((y,F(9*dot(x,y),100*K[y])))
    out=[F() for _ in range(17)]
    for z in K:
        v={z:F(1)}
        for p in range(1,len(out)):
            b={}
            for x,w in v.items():
                for y,t in nxt[x]:b[y]=b.get(y,F())+w*t
            out[p]+=b.get(z,F())
            v=b
    assert all(out[j]==0 for j in range(1,len(out),2))
    return out

@lru_cache(None)
def real_moment(i,r):
    if r==0:return F(1)
    return sum(comb(r-1,k-1)*fact(k-1)*2**(k-1)*traces(i)[k]*real_moment(i,r-k) for k in range(2,r+1,2))

@lru_cache(None)
def quadratic(i,p):
    assert p%2==0 and 2<=p<=16
    m=real_moment(i,p)*2**p/comb(p,p//2)
    return (iv.exp(R('2.172'))*rr(m))**(1/R(p))

@lru_cache(None)
def cubic(i,p):
    assert p%2==0 and p>=4
    z=R('1.8')+sqrt(R('3.24')+6*p)
    T=z*(iv.exp(R('.3')*z-z*z/24)/R('.54'))**(1/R(p))
    return sqrt(rr(rho[i])*p/8)*T

@lru_cache(None)
def value(t,i,p):
    if t=='x':return xnorm(i,p)
    if t=='z':return R(fact(p//2))**(1/R(p))
    if t=='H':return gnorm(i,p)
    if t=='C':return cubic(i,p)
    if t=='F':return quadratic(i,p)
    raise ValueError(t)

def combine(two,four):
    return sqrt(shift(two**2,four**2))

@lru_cache(None)
def triple(ids,kinds):
    # Generic sign-homogeneous product bound.
    if 'e' in kinds:
        return sum(triple(ids,kinds.replace('e',s,1)) for s in 'FC')
    def mixed(t):
        exps=[(3*t,3*t,3*t)]
        exps.extend(tuple((2 if i==j else 4)*t for i in J) for j in J)
        return min(prod(value(s,i,p) for s,i,p in zip(kinds,ids,m)).b for m in exps)
    return combine(mixed(2),mixed(4))

@lru_cache(None)
def double(ids,kinds):
    # The last two factors have independent bare mixed upper moments.
    i,j,k=ids
    m,u,v=kinds
    if m=='e':return sum(double(ids,r+u+v) for r in 'FC')
    assert u in 'xz' and v in 'xz'
    def upper(t):
        def pair(p):return value(u,j,p)*value(v,k,p)
        P=pair(4) if t==2 else pair(8)
        if t==2:
            # Interpolate the pair at order 3.
            x2=value(u,j,2)*value(v,k,2)
            P3=(x2*pair(4)**2)**(R(1)/3)
        else:
            P3=pair(6)
        return min((value(m,i,2*t)*P).b,(value(m,i,3*t)*P3).b)
    return min(combine(upper(2),upper(4)).b,triple(ids,kinds).b)

@lru_cache(None)
def matched(kinds):
    assert all(t in 'xz' for t in kinds)
    base=prod(value(t,i,2) for i,t in enumerate(kinds))
    v=R('.86388411') if kinds[0]=='x' else R(1)
    return sqrt(shift(v*base**2,base**2*sqrt(1+sum(1/R(t) for t in n)+4/R(12))))

@lru_cache(None)
def jump_pair(i,l):
    # x_j x_k (z_i-x_i)
    if not l:return R(0)
    j,k=(i+1)%3,(i+2)%3
    coeff=matched(''.join('z' if s==i else 'x' for s in J))
    return sqrt(h*l/2)*(coeff+double((i,j,k),'zxx'))+h*double((i,j,k),'Hxx')

@lru_cache(None)
def pair_jump(i,l):
    # x_i (z_j-x_j)(z_k-x_k)
    if not l:return R(0)
    j,k=(i+1)%3,(i+2)%3
    t=sqrt(h*l/2)
    out=matched(''.join('x' if s==i else 'z' for s in J))
    out+=double((i,j,k),'xzz')+double((j,i,k),'zxz')+double((k,i,j),'zxz')
    grad=R(0)
    for u,v in ((j,k),(k,j)):
        grad+=double((u,i,v),'Hxz')+triple((u,i,v),'Hxz')
    return t*t*out+t*h*grad+h*h*triple((i,j,k),'xHH')

@lru_cache(None)
def e_jump(i,j,k,l):
    # e_i x_j (z_k-x_k)
    if not l:return R(0)
    return sqrt(h*l/2)*(double((i,j,k),'exz')+triple((i,j,k),'exz'))+h*triple((i,j,k),'exH')

@lru_cache(None)
def work(l,verbose=False):
    r=3-l
    A=[c[i]*a[i]**r for i in J]
    B=[c[i]*b[i]**r for i in J]
    z=[1-h*s for s in q]
    D=[B[i]*(q[i-1]+q[(i+1)%3]-h*q[i-1]*q[(i+1)%3]) for i in J]
    p=abs(sum(A[i]*q[i]-D[i] for i in J))*matched('xxx')
    v=w=f=g=u=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        v+=abs(A[i]*q[i]-D[j]-D[k])*jump_pair(i,l)
        w+=D[i]*pair_jump(i,l)
        f+=abs(B[j]*z[k]+B[k]*z[j]-A[i])*double((i,j,k),'exx')
        g+=B[j]*z[k]*e_jump(i,j,k,l)+B[k]*z[j]*e_jump(i,k,j,l)
        u+=h*B[i]*triple((i,j,k),'xee')
    old=sum(norm(i,l,True) for i in J)
    new=sum((p,v,w,f,g,u))
    if verbose:print('lag, common, first, second, e, e-jump, e-e, total, old',l,*[float(t.b) for t in (p,v,w,f,g,u,new,old)])
    return min(old.b,new.b)

def improved(verbose=False):
    mv,nx=detail()
    for l in range(4):
        old=sum(norm(i,l,True) for i in J)
        mv[l]+=h*h/32*(work(l,verbose)**2-old**2)
    return [m.b for m in mv],nx

if __name__=='__main__':
    for i in J:
        print('i, rho, C4,C8, F4,F8',i,rho[i],*[float(x.b) for x in (cubic(i,4),cubic(i,8),quadratic(i,4),quadratic(i,8))],flush=True)
    M,N=improved(True)
    print('variance prices, noise',*[float(x.b) for x in (*M,N)])
