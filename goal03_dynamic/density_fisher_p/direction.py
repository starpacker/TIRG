"""Physical fourth moments for the P contribution modulo the visible subspace."""
from pathlib import Path
import sys,json
from functools import cache
from itertools import product
from math import factorial as fac,perm,comb,ceil,isqrt
from fractions import Fraction as F
from measure import lift
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_odd_center'))
import project as p
def up(x):
    unit=10**34
    y=isqrt((x*unit*unit)//1)
    return F(y+(y*y<x*unit*unit),unit)
def text(x,n=25):
    y=ceil(x*10**n)
    return str(y//10**n)+'.'+str(y%10**n).zfill(n)
def pieces(B):
    # A Wick layer of Z*Z versus a Wick layer of Z*conjugate(Z).
    @cache
    def dot(i,j,n,sgn):
        return sum(v*B[j][n].get(sgn*k,0)for k,v in B[i][n].items())
    L=max(B);H=[[F(0)]*(2*L+1)for i in range(2)]
    for a,b,c,d in product(B,repeat=4):
        if (a+b+c+d)%2:continue
        for i in range(min(a,b)+1):
            degree=a+b-2*i
            for j in range(min(a-i,c)+1):
                l=a-i-j
                x=(a+b+c-d)//2-a+l
                y=b-i-x
                u=c-j-x
                if min(x,y,u)<0:continue
                assert c+d-2*u==degree and l+y+u==d
                count=fac(a)*fac(b)*fac(c)*fac(d)//(fac(i)*fac(j)*fac(l)*fac(x)*fac(y)*fac(u))
                for t in (0,1):
                    # ++-- and +-+-
                    s=2*t-1
                    z=min(dot(a,b,i,s)*dot(c,d,u,s),dot(a,c,j,-s)*dot(b,d,y,-s),
                          dot(a,d,l,1)*dot(b,c,x,1))
                    H[t][degree]+=count*up(z)
    return H
def matrix(B,real):
    L=4*max(B)
    M=[[F() for _ in range(L+1)]for _ in range(L+1)]
    def row(g):return max((up(v)+up(g.get(-p,0)))/2 for p,v in g.items())
    for d,t in B.items():
        if not t[0]:continue
        r=fac(d)*t[0][0]/(1+int(real))
        sv=[F()]+[min(r/fac(d),row(t[j])*row(t[d-j]) if real else max(t[j].values()))for j in range(1,d)]
        norm=[]
        for n in range(L+1):
            v=r+(norm[n-d] if n>=d else F())
            for j in range(1,d):
                v+=comb(d,j)**2*fac(j)*perm(n,d-j)*sv[j]
                m=n+d-2*j
                if n>=j and m<=L:M[m][n]+=comb(d,j)*up(perm(n,j)*perm(m,d-j)*sv[j])
            norm.append(v)
            if n+d<=L:
                M[n+d][n]+=up(v)
                M[n][n+d]+=up(v)
    return M
def times(M,y):
    return [sum(a*b for a,b in zip(row,y))for row in M]
def bound(B):
    plus,mix=pieces(B)
    r4=min(sum(plus),sum(mix))
    assert plus[0]==0
    L=len(plus)
    M=matrix(B,True)
    y=[up((x+2*z)/8)for x,z in zip(plus,mix)]
    u=times(M,times(M,[1]))
    y=[min(x,t)for x,t in zip(y,u)]
    v=times(M,times(M,y))
    r8=sum(t*t for t in v)*F(256,70)
    assert r8>=(1+p.sigma**2)*r4**2
    old=r4+p.sigma*up(r8-r4**2)
    price=lift([F(8,3)*a for a in v],r4,r8)
    return r4,r8,up(old),up(min(price,old))
def main():
    orig=p.load('density_odd_center/center.json')
    shell={};adjust={}
    for k,words in p.polys():
        z=str(p.K[k])
        assert p.fmt(p.cov(words))==orig[z]['mass']
        assert str(words[k,])==orig[z]['linear']
        del words[k,]
        B={d:u for d,u in p.bins(words,k).items()if u[0]}
        g4,g8,w,h=bound(B)
        assert p.fmt(p.p.walk(B))==orig[z]['nonlinear']['four']
        v=p.fourth(words,k)
        assert w<=v
        shell[z]=dict(nonlin4sq=p.fmt(v),g4=text(g4),g8=text(g8),w=text(w))
        adjust[z]=text(h)
        print(z,shell[z],flush=True)
    out=dict(shell=shell,P4=text(up(2*sum(F(t['w'])for t in shell.values()))))
    assert out==json.loads((here/'direction.json').read_bytes())
    return dict(raw=out,adjust=adjust,best=text(up(2*sum(map(F,adjust.values())))))
if __name__=='__main__':
    assert __debug__
    data=main()
    print(json.dumps(data,indent=1))
    path=here/'adjust.json'
    if '--store'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(path.read_bytes())
