"""Independent orbit polynomials and exact finite-difference check, no solver imports."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement,permutations,product
from math import factorial,comb,prod
from pathlib import Path
import json,sys
assert __debug__
here=Path(__file__).resolve().parent
def fetch(stem,base='density_compensate'):
    return json.loads((here.parent/base/(stem+'.json')).read_bytes())
def audit_write(name,val):
    p=here/(name+'.json')
    if '--store'in sys.argv:
        with p.open('x',encoding='utf-8')as f:json.dump(val,f,indent=1);f.write('\n')
    else:assert val==json.loads(p.read_bytes())
    print(json.dumps(val,indent=1))
def K(i):return 9*sum(x*x for x in i)
def add(i,j):return tuple(a+b for a,b in zip(i,j))
def minus(i):return tuple(-x for x in i)
A=tuple(i for i in product(range(-3,4),repeat=3)if K(i)<=81)
o=(0,0,0)
# Canonical monomial via slot permutation, coordinate sign fold, then column order.
def key(v):
    def shape(w):
        return tuple(sorted(min(c,minus(c))for c in zip(*w)))
    return min(shape(w)for w in permutations(v))
def gram():
    d=fetch('gram')
    D=d['denominator'];P=d['T'];C=d['C']
    assert (P,C,d['delta'])==(30,35,4) and D>0
    it=iter(d['entries'])
    blocks=defaultdict(list)
    for i,j in combinations_with_replacement(A,2):
        if i!=o or j!=o:blocks[add(i,j)].append((i,j))
    sizes=Counter(tuple(sorted(map(abs,k)))for k in blocks)
    triples=Counter();quartic=Counter();nl=0
    pivots=0;minp=F(1)
    for k,count in sorted(sizes.items()):
        rows=blocks[k]
        n=len(rows);L=K(k);active=0<L<=81
        h=[[0]*n for _ in rows];v=[0]*n
        for i in range(n):
            for j in range(i+1):
                h[i][j]=h[j][i]=next(it)
            if active:v[i]=next(it)
        # Eliminate the final coordinate symbolically before all other coordinates.
        # Then eliminate the remaining rows from last to first.
        B=[[F(D*h[i][j]-v[i]*v[j],D**2)for j in range(n)]for i in range(n)]
        for i in reversed(range(n)):
            w=B[i][i]
            assert w>0
            minp=min(minp,w)
            for j in range(i):
                for a in range(j+1):B[j][a]-=B[i][a]*B[i][j]/w
        pivots+=n+active
        for a,(i,j) in enumerate(rows):
            mult=1+(i!=j)
            if active:
                # 2*(-9 i.j) = K_i+K_j-K_k. Check the total signature at once.
                error=2*P*v[a]-D*(K(i)+K(j)-L-8)
                triples[key((i,j,minus(k)))]+=count*L*mult*error
                if o in (i,j):
                    assert P*v[a]==-4*D
                    nl+=count
            for b,(u,w) in enumerate(rows):
                error=4*P*P*h[a][b]-L*C*D
                quartic[key((i,j,minus(u),minus(w)))]+=count*mult*(1+(u!=w))*error
    assert next(it,None)==None and nl==122
    assert not any(triples.values())and not any(quartic.values())
    return dict(positive=pivots,zero_leg_count=nl,min_pivot_1e12=(minp*10**12)//1,
             bins=len(blocks),cubic_orbits=len(triples),quartic_orbits=len(quartic))
# Reconstruct degree four power coefficients from f(0)...f(4) using Newton differences.
def power(z):
    c=[F()]*5
    basis=[1]
    for j in range(5):
        for i,b in enumerate(basis):c[i]+=z[0]*b/factorial(j)
        z=[v-u for u,v in zip(z,z[1:])]
        basis=[s-j*t for s,t in zip([0]+basis,basis+[0])]
    return c
def bern(z):
    p=power(z)
    return [sum(F(comb(i,j),comb(4,j))*p[j]for j in range(i+1))for i in range(5)]
m=F('2.974');beta=F('.824');e=F(1,50)
def main():
    d=fetch('candidate');r=fetch('field')
    k,la,b,L,z,c=(F(d[j]) for j in ['kappa','lam','b','L','center','corr'])
    assert F(d['mu0'])==1 and F(d['action'])==35 and F(d['charge'])==4
    R=m+k;D=F(r['D']);I=F(r['I_upper']);W=D/la
    assert b>0 and 1-c*c*b>0 and D>0 and R>0 and L>0 and 0<la<2
    # For each q>0 the rank-one Cauchy condition.
    assert all((j+R)**2>=R**2+2*c*j*R+j*j/b+j*j/L+j/D for j in map(K,A))
    S=sum(1/(R+K(i))for i in A)
    T=sum(K(i)/(R+K(i))for i in A)
    assert R*S+T==123
    n=d['n'];h=F(d['radius']*2,n)
    a,B=[[F(v,d['scale'])for v in d[j]]for j in ['a','B']]
    assert len(a)==len(B)==2*n+1 and a[0]==a[-1]==B[0]==B[-1]==0
    def val(x):
        x=F(x)
        y=x-beta;u=x-z
        dp=m-1-F(x*x,2)
        base=m*y*((m-1)*x-m*beta-x**3/6)-123*dp+la*k/2*((m+k/2)*y*y-123)
        slope=dp+la*k/2+e*m*y+35*L*e*e*u*u/la
        return base-8*e*T*u,slope+8*e*u
    for s in [-1,1]:
        for zz,name in zip(zip(*(val(s*(d['radius']+j))for j in range(5))),['base','slope']):
            coeff=power(zz)
            assert max(coeff)<=0 and coeff[0]<0
            assert coeff==list(map(F,r['tails'][str(s)][name]))
    worst=None;disc=F(1);direct=F(1)
    def M(x,w):return x*x+b*(w-c*x)**2/(1-b*c*c)
    for i in range(n):
        p=a[2*i:2*i+3];u=B[2*i:2*i+3]
        def evaluate(t):
            def at(w):return (1-t)**2*w[0]+2*t*(1-t)*w[1]+t*t*w[2]
            def diff(w):return 2*((1-t)*(w[1]-w[0])+t*(w[2]-w[1]))/h
            x=(i+t)*h-d['radius']
            c0,v=val(x)
            b0=c0+R*(S*diff(p)-(x-beta)*at(p))+T*diff(u)
            return b0+at([M(j,k)for j,k in zip(p,u)])/la,v-diff(u),b0+M(at(p),at(u))/la
        crude,V,exact=map(bern,zip(*(evaluate(t)for t in range(5))))
        for j,(f,v,f0)in enumerate(zip(crude,V,exact)):
            y=1-4*W*v
            assert y>=F(r['disc_lower'])>0
            disc=min(disc,y)
            for check in [f,f0]:
                lim=((2-la)*I-check)/T
                u0=lim-W*lim*lim-v
                assert 2*W*lim>=1 or u0>=0
                if 2*W*lim<1:
                    if check==f:
                        worst=min(worst or (u0,i,j),(u0,i,j))
                    else:direct=min(direct,u0)
    assert worst and worst[1:]==tuple(r['max_cell_0based'])
    return dict(cells=n,controls=5*n,shells=len(set(map(K,A))),min_margin_1e20=worst[0]*10**20//1,
        direct_square_margin_1e20=direct*10**20//1,disc_1e15=disc*10**15//1,
        I=r['I_upper'],b=fetch('energy')['b'],eta=str(la/2))
if __name__=='__main__':audit_write('fields',dict(shape=gram(),energy=main()))
