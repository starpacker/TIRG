"""Static B visibility from one c ray. Taylor jets by rational Sylvester solves.
Python 3, SymPy. Derivative order four is a Peano jet at pure c only.
"""
from functools import lru_cache
from itertools import product,combinations
from math import factorial
import sympy as s
import graph as g

e=(0,1)
a,b,c=g.a,g.b,g.c
alpha=s.Rational(3,4)
def run(radius):
    g.setup(radius)
    bases=g.basis
    H=g.hess(g.cos(c),bases)
    X=g.cos(c)
    comps=[tuple(bases[j] for j in block) for block in g.blocks(H)]
    blockof={p:t for t in comps for p in t}
    assert max(map(len,comps))<=3
    # Full Fourier chains with links 2c have length <=3 before reflection.
    assert all((k[0]+6,k[1]+12) not in g.keep for k in g.keep)
    def subH(K):
        ids=[bases.index(i) for i in K]
        return H.extract(ids,ids)
    def coeff(f):
        return {k:(1 if k==g.zero else 2)*v for k,v in f.items() if k in blockof}
    @lru_cache(None)
    def GD(t):
        k=len(t)
        if k>3:return {}
        f={g.zero:s.S.One}
        for i in t+(c,)*(3-k): f=g.mul(f,g.cos(i))
        return g.scale(factorial(3)//factorial(3-k),g.P(f))
    # Simultaneous columns for J, lambda and P phi^2. The third is a control.
    def B(p,q):
        j=-g.K(p)-g.K(q)
        return j
    def L(p,q):return -B(p,q)+9*(p[0]*q[0]+p[1]*q[1])
    @lru_cache(None)
    def VD(t):
        k=len(t)
        i,j=t+(c,)*(2-k)
        return [g.scale(1 if not k else 2,g.P(g.mul(g.cos(i),g.cos(j),kernel))) for kernel in (B,L,None)]
    @lru_cache(None)
    def parts(n):
        return [(I,tuple(i for i in range(n) if i not in I)) for k in range(min(n,3)+1) for I in combinations(range(n),k)]
    def rhs(t):
        n=len(t)
        val=s.zeros(1,3)
        for I,J in parts(n):
            f=GD(tuple(t[i] for i in I))
            if not f:continue
            tt=tuple(t[i] for i in J)
            if len(tt)<=2:
                val+=s.Matrix([[g.pair(v,f) for v in VD(tt)]])
            if len(I)>=2:
                for u,y in coeff(f).items():val-=y*jet(tt+(u,))
        return val
    @lru_cache(None)
    def solve(blocks):
        n=len(blocks)
        inds=list(product(*blocks))
        D=len(inds)
        M=s.eye(D)*((3-n)*alpha)
        for i,G in enumerate(blocks):
            pre=post=1
            for z in blocks[:i]:pre*=len(z)
            for z in blocks[i+1:]:post*=len(z)
            M+=s.kronecker_product(s.eye(pre),subH(G).T,s.eye(post))
        C=s.Matrix.vstack(*(rhs(t) for t in inds))
        if C.is_zero_matrix:return {t:s.zeros(1,3) for t in inds}
        U=M.inv()*C
        assert M*U==C
        return {t:U[i,:] for i,t in enumerate(inds)}
    def jet(t):
        # Group equivalent input products before solving.
        v=tuple(sorted(t,key=lambda p:(blockof[p],p)))
        return solve(tuple(blockof[p] for p in v))[v]
    for p in bases:
        assert jet((p,))[1]==g.pair(VD(())[1],g.cos(p))
        assert jet((p,))[2]==g.pair(VD(())[2],g.cos(p))
    # Taylor graph x*(C_c+z C_b+w C_e). Coefficients ordinary, not divided again.
    hid=[p for p in bases if p not in (b,c,e)]
    invH=subH(hid).inv()
    y={(0,0):X}
    def addidx(ts):return tuple(map(sum,zip(*ts)))
    def cubic(ind):
        return g.add(*(g.mul(g.mul(y[i],y[j]),y[k]) for i,j,k in product(y,repeat=3) if addidx((i,j,k))==ind))
    for n in range(1,5):
        for ind in [(i,n-i) for i in range(4) if n-i in (0,1)]:
            y[ind]={(1,0):g.cos(b),(0,1):g.cos(e)}.get(ind,{})
            y[ind]=g.add(y[ind],g.field(-invH*g.vec(cubic(ind),hid),hid))
            assert g.vec(cubic(ind),hid).is_zero_matrix
    y0={i:coeff(f) for i,f in y.items() if i!=(0,0)}
    def proj(ind):
        val=s.zeros(1,3)
        for n in range(1,sum(ind)+1):
            for ids in product(y0,repeat=n):
                if addidx(ids)!=ind:continue
                for vs in product(*(list(y0[i].items()) for i in ids)):
                    t=tuple(v[0] for v in vs)
                    u=s.prod(v[1] for v in vs)
                    row=jet(t)
                    for j in [1,2]:
                        expected=g.pair(VD(t[:-1])[j],g.cos(t[-1])) if n<=3 else 0
                        assert row[j]==expected
                    val+=row*(u/s.factorial(n))
        assert val[2]==0
        return val[:,:2]
    N=s.Matrix.vstack(proj((1,1)),proj((3,1)))
    print("R",radius,"N",N,"det",N.det(),flush=True)
    assert N.det()!=0
    return N
if __name__=='__main__':
    for r in range(3,7): run(r)
    print("B one-ray two-order rank PASS")
