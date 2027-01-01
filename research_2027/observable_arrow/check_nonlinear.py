"""Static quadrature and direct generator jets on a coupled quartic 3-site ring.

No random trajectory, reference response curve or inferred moment equations enter
the inputs to recover(). For repeatability, run with OPENBLAS_NUM_THREADS=1.
"""
from collections import defaultdict
from math import factorial, fsum
import numpy as np
from pair import recover

theta = np.array([1.1, .3, .25])
D = .7
B = .9
order = 4
scale = 200


def key(*indices):
    r = [0]*6
    for i in indices:
        r[i] += 1
    return tuple(r)


def basis():
    # Tuple order x0,y0,x1,y1,x2,y2.
    return [[{key(i): 1} for i in range(2)],
            [{key(i): 2, key(2+i): -1, key(4+i): -1} for i in range(2)],
            [{key(i,0,0): 1, key(i,1,1): 1} for i in range(2)]]


def generate(f, sign):
    # Return 200 L f in exact integers. Full Cartesian operator, before any
    # rotation fixing. All three sites have two neighbors on this ring.
    out = defaultdict(int)
    for exps,coef in f.items():
        for i,power in enumerate(exps):
            if not power:
                continue
            e = list(exps)
            e[i] -= 1
            c = coef*power
            if power>1:
                e[i] -= 1
                out[tuple(e)] += 140*c*(power-1)
                e[i] += 1
            for j,tenths in [(i,-7),(i^1,sign*9*(1 if i%2 else -1))]:
                # p_j = 1.7 z_j - .3 (left + right)_j + .25 |site|^2 z_j.
                e[j] += 1
                out[tuple(e)] += 34*tenths*c
                for k in (j,j^1):
                    e[k] += 2
                    out[tuple(e)] += 5*tenths*c
                    e[k] -= 2
                e[j] -= 1
                for k in ((j+2)%6, (j+4)%6):
                    e[k] += 1
                    out[tuple(e)] += (-6)*tenths*c
                    e[k] -= 1
    return {e:c for e,c in out.items() if c}


def jets(sign):
    ans=[basis()]
    for _ in range(order):
        ans.append([[generate(p,sign) for p in col] for col in ans[-1]])
    return ans


class Measure:
    def __init__(self,n,m,cut):
        # phi0=(r0,0) by simultaneous rotation AFTER forming invariant dot products.
        r,w = np.polynomial.legendre.leggauss(n)
        r=(r+1)*cut/2
        w=w*(cut/2)*r*np.exp(-.85*r*r-.0625*r**4)
        a=2*np.pi*np.arange(m)/m
        x,y=[(r[:,None]*g(a)).ravel() for g in (np.cos,np.sin)]
        wr=np.repeat(w/m,m)
        E=np.exp(.3*np.outer(r,x))
        core=(wr[:,None]*wr[None,:])*np.exp(.3*(np.outer(x,x)+np.outer(y,y)))
        # M[k,b,c,d,e] = E r0^k x1^b y1^c x2^d y2^e.
        # Neighbor exchange permits the last two factors to be interchanged.
        M=18
        idx=[(i-j,j) for i in range(M+1) for j in range(i+1)]
        self.row={bc:i for i,bc in enumerate(idx)}
        mats=[]
        # Center each pair of Cartesian variables around [-1,1] for powers.
        self.unit=2.
        T=np.array([(x/self.unit)**i*(y/self.unit)**j for i,j in idx])
        for k in range(M+1):
            a=core*((E.T*(w*(r/self.unit)**k)) @ E)
            t=T[:(M-k+1)*(M-k+2)//2]
            mats.append(t @ a @ t.T)
        self.mats=[a/mats[0][0,0] for a in mats]

    def dot(self,first,second):
        # E[sum_i first_i * second_i]/2. Vanishing y0 and reflection-odd terms.
        total=[]
        for f,g in zip(first,second):
            for ef,cf in f.items():
                if ef[1]:
                    continue
                for eg,cg in g.items():
                    if eg[1] or (ef[3]+ef[5]+eg[3]+eg[5])%2:
                        continue
                    i,j,k,l,m=(ef[t]+eg[t] for t in (0,2,3,4,5))
                    moment=self.mats[i][self.row[(j,k)],self.row[(l,m)]]
                    total.append(cf*cg*self.unit**(i+j+k+l+m)*moment)
        return fsum(total)/2


def compute(mu,tower):
    return np.array([[[mu.dot(f,g)/scale**k for g in cols]
                      for f in tower[0]] for k,cols in enumerate(tower)])


def rows(C,h):
    # Integral weights in x=t/h, evaluated separately for each monomial.
    wts=[np.polynomial.Polynomial(v) for v in ([1,-2,1],[0,1,-2,1])]
    Y=(C+C.transpose(0,2,1))/2
    def integrate(poly):
        return sum(X*h**k/factorial(k)*fsum(coef/(j+k+1) for j,coef in enumerate(poly.coef))
                   for k,X in enumerate(Y))
    return [(integrate(w),integrate(w.deriv()),integrate(w.deriv(2)),
             w(0),w.deriv()(0)) for w in wts]


def main():
    tower=jets(+1)
    reference=None
    for n,m,cut in [(14,14,5.),(20,20,5.),(28,28,5.),(34,36,5.5)]:
        mu=Measure(n,m,cut)
        C=compute(mu,tower)
        G=C[0]
        inferred=np.linalg.solve(G,[1,2,4*G[0,0]])
        j0=theta@G@theta
        change=None if reference is None else abs(C-reference).max()
        e=abs(inferred-theta).max()
        print("grid",n,m,cut,"J %.12f   theta err %.3g  "%(j0,e),
              "first grid" if change is None else "jet change %.3g"%change)
        reference=C
    assert e < 1.e-10 and change < 2.e-6
    Cminus=compute(mu,jets(-1))
    err=abs(Cminus-C).max()
    assert err < 2.e-9
    exact_s=2*j0*B**2/D
    print("two signs, maximum jet difference %.3g   target density %.12f"%(err,exact_s))
    print("gram min %.9g   first U derivatives"%(np.linalg.eigvalsh(G).min()),C[:,0,0])
    for k in [2,3]:
        mat=np.array([[mu.dot(f,g)/scale**(2*k) for g in tower[k]] for f in tower[k]])
        print("L^%d norms for z,p"%k, np.sqrt([mat[0,0],theta@mat@theta]))
    print("H       diffusion     b squared     density      abs err D   abs err b2  abs err density   svmin")
    prior=None
    for h in (.08,.04,.02,.01,.005):
        ans=recover(G,rows(C,h),1,h)
        neg=recover(Cminus[0],rows(Cminus,h),1,h)
        y=np.array([ans[k] for k in ('D','b_squared_raw','entropy_density_raw')])
        assert abs(neg['entropy_density_raw']-y[-1])<1.e-8
        diffs=abs(y-[D,B**2,exact_s])
        if prior is not None:
            assert all(diffs < prior/3)
        prior=diffs
        print("%.3f  %.10f  %.10f  %.10f  %.3e    %.3e    %.3e         %.5f"%
              (h,*y,*diffs,ans['time_min']))
    assert diffs[-1]<1.e-4
    print("PASS: nonlinear static quadrature and quartic time jet. No trajectory was generated.")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
