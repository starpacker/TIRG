"""Static inverse-time derivative of the averaged physical drift, exact upper prices."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
from math import prod,factorial as fac,isqrt,ceil,comb
from collections import Counter
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_cv'))
from verify import S,o,q,b,m,K,pairs,neg,add
sys.path.insert(0,str(here.parent/'stein'))
from noise import hermite
assert __debug__
N=[i for i in S if i!=o]
grid={i:j-61 for j,i in enumerate(S)}
assert all(grid[neg(i)]==-grid[i] for i in S)
ks=(9,18,45)
ns={k:sum(K(i)==k for i in N) for k in ks}
scale=10**12

def read(name):return json.loads((here.parent/name).read_bytes())
def show(x):
    y=ceil(x*10**13)
    return str(y//10**13)+'.'+str(y%10**13).zfill(13)
def up(x,p=2):
    x=F(x)
    if not x:return F()
    assert x>0
    d=10**22
    j=ceil(float(x)**(1/p)*d)
    while j**p*x.denominator<d**p*x.numerator:j+=max(1,j//10**14)
    return F(j,d)
def round_up(x,n=10**22):return F(ceil(x*n),n)

def fixed(x,v):
    r=isqrt(int(x*x*scale**2/v))
    return r if x>=0 else -r


def gaussian(outputs):
    # F_k(Z)=a_k G_k - 1/2 sum_{r+s=k} G_r G_s in centered Gaussian G.
    co=[Counter() for _ in range(5)]
    count=[0,0,0]
    for k,a in outputs.items():
        assert k!=o
        L=fixed(a,q(k)) if k in grid else 0
        if k in grid:
            count[1]+=1
            j=grid[k]
            co[0][()]+=L*L
            co[2][tuple(sorted((j,-j)))]+=L*L
        mat=[(grid[u],grid[v],fixed(-F(1,2),q(u)*q(v))) for u,v in pairs[k]]
        count[2]+=len(mat)
        for i,l,x in mat:
            co[0][()]+=2*x*x
            co[2][tuple(sorted((i,-i)))]+=4*x*x
            if L:
                co[3][tuple(sorted((-j,i,l)))]+=L*x
                co[3][tuple(sorted((j,-i,-l)))]+=L*x
                if i==j:co[1][(0,)]+=4*L*x
            for p,r,y in mat:
                co[4][tuple(sorted((i,l,-p,-r)))]+=x*y
    coeff=[]
    for deg,row in enumerate(co):
        sq=sum(v*v*prod(fac(s) for s in Counter(w).values()) for w,v in row.items())
        coeff.append(up(F(sq,fac(deg)*scale**4)))
    z=hermite(coeff,7)
    e=hermite([up(x)/scale for x in count],14)
    return {p:up(z[p//2],p)+up(e[p],p) for p in range(6,15,2)}


full=read('stein_diss/block.json')
rad=read('stein_leg/terms.json')['transfer']
leg=read('stein_leg/checked.json')['leg']
perp=read('stein_perp/checked.json')['bounds']
cost=read('stein_perp/weighted.json')
pows=range(2,29,2)
S0={p:F((full.get(str(p)) or rad[str(p)])['root']['upper']) for p in pows}
B={p:F((full.get(str(p)) or rad[str(p)])['0']['upper']) for p in pows}
W={p:F(perp[str(p)]['new']) if str(p) in perp else up(B[p]/9,p) for p in pows}
for p,row in cost.items():
    B[int(p)]=min(B[int(p)],F(row[str(int(p)//2-1)]['bound']))
sqrtT={p:up(B[p]*81**(p//2-1),p) for p in pows}

@cache
def single(k,p):
    n=p//2
    v=F(2*B[p],ns[k]*k*2**n)
    opts=[up(v,p),W[p]*up(F(1,2))]
    if str(p) in leg[str(k)]:opts.append(F(leg[str(k)][str(p)]['upper']))
    return min(opts)

def normal(p):return up(prod(range(1,p,2))/m**(p//2),p)
def circle(k,p):return up(fac(p//2)/(m+k)**(p//2),p)
@cache
def volume(p):
    t=[F(1)]
    for n in range(1,p//2+1):
        val=sum(F(comb(n-1,j-1)*fac(j-1)*2**(j-1))*sum(1/q(i)**j for i in N)*t[n-j]
                for j in range(1,n+1))
        t.append(round_up(val))
    return up(t[-1],p)
def exponent(p,r):return 2*ceil(F(p*r,2*(r-p)))
def cov(p,disp,gauss):
    return min(disp(r)*gauss(exponent(p,r)) for r in pows if r>p and exponent(p,r)<=48)
def mul(p):
    # Multiplication by G_perp, restricted output set of size <=122.
    return up((1+F(0))*sum(1/q(i) for i in N))*up(244*prod(range(1,p,2)),p)

def price(k):
    full=k==0
    outputs={i:F(K(i),25)-b for i in N}
    if not full:outputs={next(i for i in N if K(i)==k):F(k,25)-b}
    z=gaussian(outputs)
    result={}
    for p,val in z.items():
        W1=lambda r:W[r] if full else single(k,r)
        V=volume if full else lambda r:circle(k,r)
        n=[val]
        if full:
            # Sup |.04 K-b|/sqrt(K) on the nonzero ball.
            n.append(max(abs(F(K(i),25)-b)*up(F(1,K(i))) for i in N)*sqrtT[p])
        else:n.append(abs(F(k,25)-b)*W1(p))
        n.extend([cov(p,W1,normal),cov(p,lambda r:S0[r],V),
                  S0[2*p]*W1(2*p),cov(p,lambda r:W[r],mul if full else volume),
                  (up(122) if full else 1)*W[2*p]**2/2])
        result[p]=dict(terms=list(map(show,n)),norm=show(sum(n)))
    return result

def run():return {k:price(k) for k in (0,9,18,45)}
if __name__=='__main__':print(json.dumps(run(),indent=1))
