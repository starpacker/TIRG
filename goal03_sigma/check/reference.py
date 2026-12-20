"""Stationary ordered connected-tree recursion, independent of the supplied code.
All enclosures are rational. There are no simulation draws or fitted parameters.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial as fac, comb
from itertools import product
from pathlib import Path
import json, hashlib

ROOT = Path(__file__).resolve().parents[2]
H = F(1,250)
p = ((1,0),(1,2),(-1,-1),(-1,-1))
placements = (F(1,6),F(4,6),F(1,6))
def dot(i,j): return sum(a*b for a,b in zip(i,j))
def add(i,j): return tuple(a+b for a,b in zip(i,j))

def wedge():
    # literal expansion as a product of two increments, no symmetrization
    for i,j,z in ((0,1,1),(1,2,1),(1,1,-1),(0,2,-1)):
        yield i,j,z
        yield j,i,-z

def algebra():
    weights = defaultdict(F)
    rows = defaultdict(F)
    for u,v,c in ((1,1,6),(1,2,-8),(1,3,2),(2,2,1)):
        for a,b in ((u,v),(v,u)):
            rows[a,b] += F(c,2)
            for m in range(a,5-b):
                t = [m-a,m,m+b]
                for i,j,z in wedge():
                    for k,y in enumerate(placements):
                        for l,r in [(j,k),(k,j)]:
                            weights[t[i],m,t[l],t[r]] += F(c*z,4*a*b*(5-a-b))*y
    w = {k:y for k,y in weights.items() if y}
    assert all(w[tuple(4-u for u in t)]==-y for t,y in w.items())
    assert all(w[i,j,l,k]==y for (i,j,k,l),y in w.items())
    assert len(w)==172 and sum(abs(y) for y in w.values())==F(475,12)
    assert sum(y*y for y in w.values())==F(3341,192)
    # T_i = B(1-S)^i/(i+1), convert to unit-square cell weights
    for u,v in product(range(3),repeat=2):
        cells = sum(y/(a*b) for (a,b),y in rows.items() if a>u and b>v)
        op = sum(F((-1)**(u+v)*comb(i,u)*comb(j,v),(i+1)*(j+1))
                 for i in range(3) for j in range(3-i) if i>=u and j>=v)
        assert cells==op
    c = {}
    for i in range(4):
        for j in range(4-i):
            total = sum(y*a**i*b**j for (a,b),y in rows.items())/(fac(i+1)*fac(j+1))
            if i+j<3: assert total==int(i+j==0)
            else: c[i+1,j+1]=total
    assert c=={(1,4):F(1,4),(4,1):F(1,4),(3,2):F(1,6),(2,3):F(1,6)}
    assert F('5.4e-6')/H**3==F(675,8)
    # Curl derivatives from the entire ordered quadratic convolution.
    a,b=p[0],p[2]
    modes = [(i,j,k) for i,j,k in product(range(-3,4),repeat=3) if i*i+j*j+k*k<=9]
    def d(i,j):
        i,j=i+(0,),j+(0,)
        return sum((-9*F('.02')*dot(r,s)*((r==tuple(-v for v in i))+(s==tuple(-v for v in i)))
                    for r,s in product(modes,repeat=2) if add(r,s)==j),F(0))
    assert 2*(d(a,b)-d(b,a))==F('-.72')
    assert [(y,-x) for x,y in [add(a,b),p[1],b]]==[(-1,0),(2,-1),(-1,1)]
    # x,y -> -y,-x sends (a-b,c,-b) into (a,-a-b,b)
    assert [(-y,-x) for x,y in [add(a,b),p[1],b]]==[(1,0),(-2,-1),(1,1)]
    assert all(add(i,j)!=(0,0) for i,j in product(p,p))
    shell=[sum(dot(u,u)==l for u in modes) for l in [1,2,5]]
    assert shell==[6,12,24]
    rr=127*123/F('.16')**2
    assert F('.0472')**8>24*F('.001')**4
    for n,r in zip(shell,['3.31','3.04','2.79']):
        assert (F(r)-F('.0472'))**8>rr/(8*n)
    assert F(475,12)*F('3.31')*F('3.04')**2*F('2.79')<3400
    return rows,w

def response(mass,beta,g=F('.02')):
    # Propagate simultaneous latest legs forward; sources factor into
    # Gaussian two-point functions and a lower connected cumulant.
    def q(k): return mass+9*dot(k,k)
    def vertex(i,j): return -9*g*dot(i,j)-beta/2
    @lru_cache(None)
    def evolve(k,t):
        a=max(t)
        late=[i for i,u in enumerate(t) if u==a]
        rate=sum(q(k[i]) for i in late)
        source=defaultdict(F)
        out=defaultdict(F)
        for i in late:
            if len(k)==3:
                j,l=[j for j in range(3) if i!=j]
                x,y=([q(k[j]) if t[j]<d<=a else 0 for d in (1,2)],
                     [q(k[l]) if t[l]<d<=a else 0 for d in (1,2)])
                source[x[0]+y[0],x[1]+y[1]]+=2*vertex(k[j],k[l])/(q(k[j])*q(k[l]))
            else:
                for j in range(4):
                    if i==j:continue
                    u,v=[l for l in range(4) if l not in (i,j)]
                    s=add(k[i],k[j])
                    assert 0<dot(s,s)<=9
                    x,y=[q(k[j]) if t[j]<d<=a else 0 for d in (1,2)]
                    force=2*vertex(tuple(-v for v in k[j]),s)/q(k[j])
                    for (b,c),z in evolve((s,k[u],k[v]),(a,t[u],t[v])).items():
                        source[x+b,y+c]+=force*z
        if a==0:
            return {(0,0):sum(source.values())/rate}
        def initial(r):
            k=list(r); k[a-1]=rate
            return tuple(k)
        for r,z in evolve(k,tuple(min(a-1,j) for j in t)).items():
            assert r[a-1]==0
            out[initial(r)]+=z
        for r,z in source.items():
            if not z:continue
            assert r[a-1]!=rate
            out[r]+=z/(rate-r[a-1])
            out[initial(r)]-=z/(rate-r[a-1])
        return {k:v for k,v in out.items() if v}
    mat=defaultdict(F)
    for i,j,z in wedge():
        for k,w in enumerate(placements):
            for (x,y),coef in evolve(p,(i,1,j,k)).items():
                mat[x,y]+=x*y*coef*z*w/2
                mat[y,x]+=x*y*coef*z*w/2
    tri=evolve((add(p[0],p[2]),p[1],p[3]),(0,0,0))[0,0]
    assert sum(mat.values())==-36*g*tri
    return {r:v for r,v in mat.items() if v}

def digits(x,up=False,n=25):
    v=(-((-x*10**n)//1) if up else (x*10**n)//1)
    return ('-' if v<0 else '')+str(abs(v)//10**n)+'.'+str(abs(v)%10**n).zfill(n)

@lru_cache(None)
def avg(z):
    # integrate the two consecutive Taylor polynomials, degree 21 and 22.
    assert 0<z<3
    lo=sum((-z)**i/fac(i+1) for i in range(22))
    return lo,lo+z**22/fac(23)

def price(rows,mat):
    low,high=F(0),F(0)
    for (x,y),c in mat.items():
        for (a,b),w in rows.items():
            l,h=avg(H*x*a); u,v=avg(H*y*b)
            low+=w*c*(l*u if w*c>0 else h*v)
            high+=w*c*(h*v if w*c>0 else l*u)
    assert high-low<F('1e-18')
    return low,high

@lru_cache(None)
def basis(a,n=16):
    # Degree n Bernstein coefficients of the Taylor polynomial on [0,3h].
    z=3*H*a
    b=[]
    for k in range(n+1):
        # falling-factorial ratio via binomial identity
        b.append(sum((-z)**i * F(comb(n-i,k-i),fac(i)*comb(n,k)) for i in range(k+1)))
    return b,z**(n+1)/fac(n+1)

def signed(mat,i,j):
    coeff=defaultdict(F)
    error=F(0)
    for (x,y),w in mat.items():
        a,e=basis(x)
        b,d=basis(y)
        f=w*x**i*y**j
        error+=abs(f)*(e+d+e*d)
        for r,h in enumerate(a):
            for s,t in enumerate(b):
                coeff[r,s]+=f*h*t
    return max(coeff.values())+error

def main():
    assert __debug__
    rows,w=algebra()
    ref=ROOT/'TIRG_03_Sigma_check.py'
    assert hashlib.sha256(ref.read_bytes()).hexdigest()=='1edda22f9aff548038a4ecc54f55ee21c9f34194a1d25149e3ca1805f915b02d'
    # Only compare after independently constructing weights and rate tables.
    import sys
    sys.path.insert(0,str(ROOT))
    import TIRG_03_Sigma_check as src
    assert w==src.weights()
    out={}; bernstein={}
    rect=lambda lo,hi:[digits(lo),digits(hi,True)]
    for m in ['1','2.670105867352688','2.974','3']:
        assert not response(F(m),F('.824'),F(0))
        for b in ['0','.654','.824','.996']:
            mat=response(F(m),F(b))
            assert mat==src.mix(m,b,F(1,3))
            low,high=price(rows,mat)
            leading=sum(mat.values())
            assert (high<0 if b=='0' else low>0)
            if m=='2.974' and b=='.824':
                assert F('8.093e-7')<low-leading<=high-leading<F('8.094e-7')
                a=signed(mat,3,0); d=signed(mat,2,1)
                assert a/2+d/3 < F('-.918')
                sep=sum(abs(w)*(x**3/2+x*x*y/3) for (x,y),w in mat.items())
                assert sep>F(675,8)
                bernstein=dict(U30_upper=digits(a,True),U21_upper=digits(d,True),
                             signed_price_upper=digits(a/2+d/3,True),separate=rect(sep,sep))
            out[m+','+b]=dict(rates=len(mat),K00=rect(leading,leading),finite=rect(low,high),
                           gain=rect(low-leading,high-leading),raw=rect(low*H**2,high*H**2))
    return dict(scope='OU formal response only, order two in the whole quadratic vertex',
                weights=len(w),l1=str(sum(map(abs,w.values()))),passive_exact_zero=True,
                reference=out,bernstein=bernstein)
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
