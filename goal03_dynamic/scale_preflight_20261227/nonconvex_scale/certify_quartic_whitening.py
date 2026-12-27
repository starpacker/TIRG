"""Outward nominal camera fourth-moment quadratic metric vs frozen dyadic whitening.
Exact rational quantization plus matrix product roundoff allowance."""
from quartic_camera_stationarity_basis import *
from fractions import Fraction as F
from math import factorial,prod
def run9():
    import time
    t=time.time();data=json.loads((here/'quartic_camera_stationarity_basis.json').read_text());O=[tuple((tuple(k),j)for k,j in w)for w in data['orbits']];idx={w:i for i,w in enumerate(O)};n=len(O)
    D=10**20;N=np.zeros((n,n),dtype=object);C=np.zeros((n,n),dtype=np.int64)
    modes=sorted(S.camera('A'))
    for W in combinations_with_replacement(modes,4):
        if any(sum(k[j]for k in W)for j in range(3)):continue
        m=prod(factorial(v)for v in Counter(W).values());R=[S.inv(S.rates[k])for k in W];M=[]
        for r in R:
            assert max(abs(x)for x in r.flat)<5000
            M.append(np.array([int((x*D)//1)for x in r.flat],dtype=object).reshape(5,5))
        rows=[]
        for times in product(range(5),repeat=4):
            k,s=canon(W,times)
            if s:rows.append((idx[k],times,s))
        scale=24//m
        for i,a,s in rows:
            for j,b,u in rows:
                N[i,j]+=scale*s*u*prod(M[o][a[o],b[o]]for o in range(4));C[i,j]+=scale
    Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q);LL=L@L.T;err=[]
    # gamma_n conservative binary64 bound, use Frobenius/row sum of abs product.
    sexp=F(4*5001**3,D);roundprod=F(1,10**12) # >gamma_427 for ordinary IEEE double
    AB=abs(L)@abs(L).T
    for i in range(n):
        row=F(0)
        for j in range(n):
            a=F(int(N[i,j]),24*D**4);e=F(int(C[i,j]),24)*sexp
            diff=abs(a-F(float(LL[i,j])))+e+roundprod*(F(float(AB[i,j]))+1)
            row+=diff
        err.append(row)
    delta=max(err);print('metric max row error',float(delta),flush=True)
    # Approximate inverse as fixed binary numbers; verify ||I-X L||_F<1 with conservative product fee.
    X=np.linalg.inv(L);P=X@L-np.eye(n);roundinv=1e-12*(np.linalg.norm(abs(X)@abs(L),'fro')+n)
    invres=np.linalg.norm(P,'fro')+roundinv
    assert invres<1e-4
    # Include wide explicit arithmetic allowance for Frobenius norms and matrix multiplication.
    Xupper=float(np.linalg.norm(X,'fro')*(1+1e-9)+1e-12);resupper=float(invres*(1+1e-9)+1e-12)
    invbound=Xupper/(1-resupper);rel=float(delta)*invbound**2
    # previous certified actual inverse tensor vs *nominal* form <=1+1e-10.
    factor=(1+rel)*(1+1e-10)
    out=dict(scope='outward rational nominal metric entry intervals; conservative IEEE product/inverse norm allowance, actual camera coefficient unpriced',max_row_delta=str(delta),max_row_delta_display=float(delta),inverse_frobenius_upper=invbound,inverse_residual_upper=resupper,strict_factor_candidate=factor,factor_rounded_up=1+float(np.ceil((factor-1)*1e6))/1e6,elapsed=time.time()-t)
    (here/'certify_quartic_whitening.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run9()
