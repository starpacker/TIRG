"""Pilot pricing on the auxiliary inflated innovations used in profile.
No integration for a confidence statement and no trajectories.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'profile'))
import ether
from ether import np,K
from scipy.special import rel_entr
def field(r,m):
    a=r.normal(size=(m,123))
    t=(a[:,:61]+1j*a[:,62:])*np.sqrt(.5)
    return np.column_stack((t,a[:,61],t[:,::-1].conj()))
def study():
    m=8
    rng=np.random.default_rng(1072784)
    cleanup,fn=ether.prepare()
    rows=[]
    try:
        for _ in range(256):
            x=field(rng,32)/np.sqrt(K+1.6)
            u=field(rng,32*m)
            # The auxiliary inflation differs from both physical proposal kernels.
            rows.append(fn(np.repeat(x,m,0),u))
    finally:cleanup()
    lw,b,e,lr,A,B=np.concatenate(rows).T
    w=np.exp(lw)
    w/=w.mean()
    L=np.exp(lr)*1.1*1.0001**122
    p=np.exp(np.minimum(A,0))
    print('L,e,δA,α',np.mean(w*L),np.mean(w*e),np.sqrt(np.mean(w*L*(A-B)**2)),np.mean(w*L*p))
    def estimate(q):
        d=rel_entr(p,q)+rel_entr(1-p,1-q)
        z=w*L
        rej=(1-p)
        y=(L*(rej-(1-q))).reshape(-1,m)
        t=(y.sum(1)**2-(y*y).sum(1))/(m*(m-1))
        a=d*L
        v=a.reshape(-1,m)
        c=(v.sum(1)**2-(v*v).sum(1))/(m*(m-1))
        return np.array([np.mean(z*d),np.sqrt(np.mean(z*d*d)),np.sqrt(np.mean(w[::m]*c)),
                         np.mean(z*(rel_entr(p,q)+q-p)),np.mean(w[::m]*t),np.quantile(d,.9999),d.max()])
    print('width, floor, mean, rms, E[d|x] rms, acc ψ, reject Δ², q.9999,max')
    for t in (.001,.002,.003,.004,.005,.006,.007,.008,.010,.012):
        q=np.exp(-t*np.logaddexp(0,-B/t))
        for a in [1e-4,1e-5,1e-6]:
            print(t,a,*map(float,estimate(np.clip(q,.1,1-a))))
    # Screen the minimum choice of comparison probability.
    for a in [.01,.1,.2,.3,.4,.5,.6,.7,.8]:
        q=np.clip(np.exp(-.0035*np.logaddexp(0,-B/.0035)),a,1-1e-5)
        print('qmin',a,*map(float,estimate(q)))
if __name__=='__main__':study()
