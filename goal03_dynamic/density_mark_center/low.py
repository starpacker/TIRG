"""Exact divided Wick coefficients of N'g/2 through degree five."""
from pathlib import Path
from itertools import combinations
import sys, math
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_adjoint4'))
import certificate as ce
from certificate import F,c,prod,cache
q=[F(y,500)for y in c.q]
xi=[4*(v-q[61])/v**2 for v in q]
@cache
def C(a,b):
    p=c.ix.get(c.w[a]+c.w[b])
    if p is None or p==61:return F()
    u,v,t=q[a],q[b],q[p]
    return (u*(u-t)+v*(v-t))/(50*(t+u+v))
def pair(i,j,k,l):
    p=c.ix.get(c.w[i]+c.w[j])
    return xi[p]*C(i,j)*C(k,l) if p is not None else F()
def Z(h):
    if len(h)==4:
        a,b,j,k=h
        return 8*(pair(a,b,j,k)+pair(a,j,b,k)+pair(a,k,b,j))
    if len(h)==3:
        a,b,k=h
        return -2*(q[a]*xi[a]*C(b,k)+q[b]*xi[b]*C(a,k)+q[k]*xi[k]*C(a,b))
    if len(h)==2:
        a,b=h
        return 8*sum(xi[p]*C(a,i)**2/q[i]for i in range(123)if(p:=c.ix.get(c.w[a]+c.w[i]))is not None)
    if len(h)==1:return F()
    assert not h
    return sum(Z(bytes([i,122-i]))/(4*q[i])for i in range(123))
@cache
def blocks(n):
    return [(idx,tuple(k for k in range(n) if k not in idx))for i in range(max(0,n-4),min(n,4)+1)for idx in combinations(range(n),i)]
def low(h,g,a,w):
    z={H:Z(H)for H in g}
    M=math.lcm(*(t.denominator for t in z.values()))
    zz={v:int(z[H]*M)for H in z for v in ce.orbit(H)}
    gg={v:g[H]for H in g for v in ce.orbit(H)}
    B=24*c.L**4
    @cache
    def contraction(Q,s):
        terms=((t,24//c.mul(t))for t in gg if len(t)==4)if s==4 else c.replacement(Q,s)
        return [(u,bytes(122-i for i in u),B*500**s//(prod(c.q[i]for i in u)*c.mul(u)))for u,m in terms]
    def phys(H):
        r=0
        for A,B0 in blocks(len(H)):
            I=bytes(H[i]for i in A)
            J=bytes(H[i]for i in B0)
            p=-sum(c.w[i]for i in I)
            for s in range(5-max(len(A),len(B0))):
                for u,v,t in contraction(p,s):
                    r+=zz[bytes(sorted(I+u))]*gg[bytes(sorted(J+v))]*t
        return F(r,ce.T*M*B)+F(g.get(H,0),ce.T)*sum(q[i]*xi[i]for i in H)
    p=[phys(H)/prod(q[i]for i in H)for H in h]
    ng=sum(u*v/t for u,v,t in zip(a,p,w))
    assert p[0]==sum(z[H]*a[i]*c.orbit(H)/c.mul(H)for i,H in enumerate(g))
    return z,p,ng
if __name__=='__main__':
    h,g,l,a,w=ce.low()
    z,p,ng=low(h,g,a,w)
    print(float(z[b'']),float(p[0]),float(ng))
    print([float(sum(v*v/t for H,v,t in zip(h,p,w) if len(H)==d))for d in range(6)])
