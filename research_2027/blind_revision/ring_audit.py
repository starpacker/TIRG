"""Second path, vectorized chronological counts and quadrature-free log formula checks."""
import numpy as np
from scipy.special import betaln,gammaln,logsumexp
import json,math
from sources import get_ring,save
from test3 import certificate,logmix,fixed
def recalc(x,k,j):
    z=(x/(2*np.pi)+j/16)%1
    b=((z<.10)|((z>=.14)&(z<.24))|((z>=.28)&(z<.38))|((z>=.42)&(z<.52))).astype(np.int64)
    w=np.bincount((4*b[:-2*k]+2*b[k:-k]+b[2*k:]).ravel(),minlength=8).tolist()
    v=(b[k:-k-1]*b[k+1:-k]).astype(bool)
    B=np.bincount((2-b[:-2*k-1]-b[2*k+1:])[v],minlength=3).tolist()
    T=[w[7],w[3]+w[6],w[2]]
    cert=certificate(w)
    return dict(words=w,B=B,k=k,T=logmix(T,k),exposure=logmix(B,k+1),fixed=min(fixed(T,k),fixed(B,k+1)),
                tv=float(cert[0]) if cert else None,cap=float(cert[3]*sum(w)/k) if cert else None)
def run():
    raw,h=get_ring()
    v=json.load(open('ring.json'))
    a=np.loadtxt(raw)
    assert a[0,-1]==0 and h==v['sha256']
    x=a[1:,:-1]
    assert np.allclose(a[:,-1],np.arange(len(a))/150,atol=0.000334,rtol=0)
    for j,row in enumerate(v['rows']):
        for u in row.values():
            if u is None:continue
            r=recalc(x,u['k'],j)
            assert u['words']==r['words'] and u['B']==r['B']
            assert abs(u['Tlog']-r['T'])<1e-6 and abs(u['Blog']-r['exposure'])<1e-6
            assert abs(u['legacy']-r['fixed'])<1e-6
    j=max(range(16),key=lambda i:v['rows'][i]['best']['score'])
    k=v['rows'][j]['best']['k']
    r={name:recalc(data,k,j) for name,data in [('original',x),('with_first_row',a[:,:-1]),
          ('odd_columns',x[:,::2]),('even_columns',x[:,1::2]),('early',x[:len(x)//2]),('late',x[len(x)//2:])]}
    print(j,k)
    for key,z in r.items():print(key,z['T'],z['exposure'],z['tv'],z['cap'])
    save('ring_audit.json',r)
if __name__=='__main__':run()
