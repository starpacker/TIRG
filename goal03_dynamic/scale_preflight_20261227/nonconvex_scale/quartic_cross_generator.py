"""Fourier Wick representation of the frozen Gaussian reference mixed cross tangent.
s=grad h0+c DB0, a=b−grad h0, second skew=-grad ell0. Auxiliary control only."""
from collections import defaultdict,Counter
from itertools import combinations
from math import factorial
import numpy as np,json,time
from pathlib import Path
from fast_hodge_score_values import Fast
from fixed_witness_wick_resolvent import raw_poly,eval_raw
from physical_quartic_batch_tangent import M,K,N,i0,q,c,realnoise,bc
here=Path(__file__).resolve().parent
def build():
    F=Fast(2.974,c);S=F.S;v=1/q
    # raw b, G0 and a0 converted to Wick. Skew.terms index i maps to out N-1-i.
    gb=[defaultdict(float)for _ in range(N)];ab=[defaultdict(float)for _ in range(N)]
    for i,(j,k,f)in enumerate(S.sk.terms):
        out=N-1-i
        for j0,k0,p in zip(j,k,S.gc[i]):
            word=tuple(sorted((int(j0),int(k0))));G=float(p);A=float((K[j0]+K[k0]-K[i])/2-p-c/2)
            gb[out][word]+=G;ab[out][word]+=A
            if j0+k0==N-1:gb[out][()]+=G*v[j0];ab[out][()]+=A*v[j0]
    gb[i0][()]+=S.const
    # a pure skew reference has no constant after Wick normal order.
    ab[i0][()]+=S.sk.div[i0].real
    assert abs(ab[i0][()])<1e-10,ab[i0][()]
    ab[i0].pop((),None)
    # Rlead=-F0 G0. Normal ordered product by Wick linear slot.
    ell=defaultdict(float)
    for i,(j,k,f)in enumerate(S.sk.terms):
        out=N-1-i;R=defaultdict(float)
        for j0,k0,f0 in zip(j,k,f):
            k0=int(k0)
            for u,g in gb[j0].items():
                z=-f0*g
                R[tuple(sorted(u+(k0,)))]+=z
                for k1,l in enumerate(u):
                    if l+k0==N-1:R[u[:k1]+u[k1+1:]]+=z*v[k0]
        for u,r in R.items():
            w=tuple(sorted(u+(i,)));ell[w]+=q[out]*r/(q[out]+sum(q[k]for k in u))
    # Gradient -ell in Fourier component out.
    eg=[defaultdict(float)for _ in range(N)]
    for w,a in ell.items():
        for j,k in enumerate(w):eg[N-1-k][w[:j]+w[j+1:]]-=a
    return gb,ab,eg,ell
def real_vector_from_wick(X,d):
    out=np.empty_like(X)
    # general complex-valued raw polynomial evaluation (all retained momenta)
    for i,P in enumerate(d):
        p=raw_poly(P);z=np.zeros(len(X),complex)
        for w,a in p.items():z+=a*(np.prod(X[:,w],axis=1)if w else 1)
        out[:,i]=z
    return out
if __name__=='__main__':
    t=time.time();s,a,e,ell=build();F=Fast(2.974,c);S=F.S;rng=np.random.default_rng(202612270655);X=realnoise(rng,4,N)/np.sqrt(q)
    b0,g0=S.h0(X);_,eg,_=S.eval(X,S.C(X));g=S.G0(X)
    err=[float(np.max(abs(real_vector_from_wick(X,s)-g))),float(np.max(abs(real_vector_from_wick(X,a)-(bc(X)-g)))),float(np.max(abs(real_vector_from_wick(X,e)+eg)))]
    print('audit',err,flush=True);assert max(err)<1e-8
    O=dict(scope='Gaussian comparison mixed cross polynomial generator, independent quadrature replay',counts=[sum(len(x)for x in d)for d in [s,a,e]],ell_words=len(ell),audit=err,elapsed=time.time()-t)
    (here/'quartic_cross_generator.json').write_text(json.dumps(O,indent=2)+'\n');print(O)
