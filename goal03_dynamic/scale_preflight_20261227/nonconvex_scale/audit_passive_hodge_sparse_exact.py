"""Exact rational raw Fourier coefficient validation of first Hodge residual on sparse fields.
Independent of Jacobi/FFT, no expectation claim."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from passive_mehler_jacobi import *
keys=tuple(map(tuple,M.keys));Kint=list(map(int,K));qh=[F(k)+F(7,2) for k in Kint]
def idx(v):return M.idx.get(tuple(v),None)
def rem(i,j):return idx(tuple(-a-b for a,b in zip(keys[i],keys[j])))
@lru_cache(None)
def f(i,j):
    k=rem(i,j)
    if k is None:return F(0)
    bi=F(Kint[j]+Kint[k]-Kint[i],2);bj=F(Kint[i]+Kint[k]-Kint[j],2)
    return -2*(bi-bj)/(qh[i]+qh[j]+qh[k])
@lru_cache(None)
def w4(i,word):
    s=F(0)
    for a in word:
        j=rem(i,a)
        if j is not None:s+=f(i,j)
    return s/(24*(qh[i]+sum(qh[a]for a in word)))
@lru_cache(None)
def w2(i,a,b):
    z=-F(5,4)*(f(i,a)+f(i,b))
    z+=12*sum(w4(i,tuple(sorted([a,b,p,N-1-p])))for p in range(N))
    return z/(qh[i]+qh[a]+qh[b])
def raw_f3(i,j,w):return 4*(w4(j,tuple(sorted((i,)+w)))-w4(i,tuple(sorted((j,)+w))))
def raw_f1(i,j,a):return 2*(w2(j,i,a)-w2(i,j,a))
def calc(x):
    C={i:F(5,2)*a for i,a in x.items()}
    for p,q,r in product(x,repeat=3):
        i=idx(tuple(a+b+c for a,b,c in zip(keys[p],keys[q],keys[r])))
        if i is not None:C[i]=C.get(i,F(0))-x[p]*x[q]*x[r]/6
    out=[F(0)]*N
    for i in range(N):
        for j,v in C.items():
            if not v:continue
            a=rem(i,j)
            if a in x:out[N-1-i]-=raw_f1(i,j,a)*x[a]*v
            for w in product(x,repeat=3):
                if tuple(sum(keys[j][z]for j in (i,j)+w) for z in range(3))==(0,0,0):
                    out[N-1-i]-=raw_f3(i,j,tuple(sorted(w)))*x[w[0]]*x[w[1]]*x[w[2]]*v
    return np.array([float(a)for a in out])
def run():
    x=[{i0:F(2,3),M.idx[(1,0,0)]:F(1,7),M.idx[(-1,0,0)]:F(1,7)},{i0:F(-1,2),M.idx[(1,1,0)]:F(1,5),M.idx[(-1,-1,0)]:F(1,5),M.idx[(1,0,0)]:F(-1,9),M.idx[(-1,0,0)]:F(-1,9)}]
    out=[]
    for p in x:
        X=np.zeros((1,N),complex)
        for j,v in p.items():X[0,j]=float(v)
        exact=calc(p);num=-Jacobi(3.5).F1C_jacobi(X)[0];err=float(np.max(abs(exact-num)));assert err<1e-12
        out.append(dict(field={str(j):str(v)for j,v in p.items()},norm=float(np.linalg.norm(exact)),max_abs_error=err))
    d=dict(scope='exact Fraction coefficient check on sparse rational original physical states, no moment claim',rows=out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(d,indent=2)+'\n');print(d)
if __name__=='__main__':run()
