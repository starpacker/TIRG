"""Exploratory odd-relaxation inversion at previously predicted cycles, using bits only."""
from pathlib import Path
import json,math,argparse
import numpy as np
from scipy.special import betaln
from scipy.linalg import expm
from blind import TESTS,PHASE,FS,N
from sources import digest,save
from ring_gap import alpha

CUT=math.log(4*TESTS/.01)+1e-6
def synthetic():
    # Verify VQ representation, PSD-shift domination, and multiplier.
    idx=np.arange(6)
    J=np.eye(6)[idx^1]
    L=np.zeros((6,6))
    for i in idx:
        L[i,(i+2*(1 if i%2 else -1))%6]=1
        L[i,i^1]=.3
        L[i,i]=-1.3
    assert np.allclose(J@L@J,L.T)
    f=np.ones(6)
    rng=np.random.default_rng(87)
    for t in (.01,.2,.6,1,4,10):
        K=expm(t*L)
        Q=J@K
        beta=max(0,-np.linalg.eigvalsh(Q)[0])
        G=(Q+beta*np.eye(6))/(1+beta)
        assert np.linalg.eigvalsh(G)[0]>-1e-12
        for r in range(30):
            u=rng.random((6,6))
            D=u-J@u.T@J
            T=expm(.7*L)*(1+.97*D)
            V=T@J
            assert np.allclose(V@Q,T@K)
            for m in (1,2,5,10,30):
                a=f@np.linalg.matrix_power(V@Q,m)@f/6
                b=f@np.linalg.matrix_power(V@G,m)@f/6
                assert a>=0 and a/(1+beta)**(m-1)<=b+1e-9 and b<=1+1e-9
    print('PASS 900 odd-reversal comparisons')

def compute(v,root):
    f=root/(v['id']+'.bits')
    raw=f.read_bytes()
    assert digest(raw)==v['id']
    z=np.unpackbits(np.frombuffer(raw,dtype=np.uint8),bitorder='little')
    p,m=v['period'],v['cycles']
    off=v['phase']*p//PHASE
    j=(p//8)*v['mode']
    x=z[off:off+m*p].reshape(m,p).astype(np.int8)
    D=np.sign(x[:,j:p//2-j].sum(axis=1)-x[:,p-p//2+j:p-j].sum(axis=1))
    assert int((D>0).sum())==v['left'] and int((D<0).sum())==v['right']
    stats=[]
    for d in (1,2,3,4):
        s=0.
        for a in range(d):
            sub=D[a::d]
            plus=int((sub>0).sum())
            minus=int((sub<0).sum())
            s+=(plus+minus)*math.log(2)+betaln(plus+1,minus+1)
        if d==1:assert abs(s-v['log_e'])<1e-8
        gap=((d-1)*p+2*j)*1000/FS
        lim=math.expm1((s-d*CUT)/(m-d))
        assert lim<1
        tau=0.
        if lim>0 and gap>0:
            lo,hi=0.,4096.
            for _ in range(55):
                mid=(lo+hi)/2
                if alpha(mid)>lim:lo=mid
                else:hi=mid
            tau=gap/(2*hi)
        stats.append(dict(d=d,gap_ms=gap,beta=max(0.,lim),tau_ms=tau))
    return dict(id=v['id'],**max(stats,key=lambda w:w['tau_ms']))

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('series',nargs='?',choices=['first','repeat'])
    series=a.parse_args().series
    if not series:synthetic()
    else:
        rows=json.loads(Path(series+'_pred.json').read_text())['results']
        root=Path('blind')/series
        save(series+'_gap.json',[compute(v,root) for v in rows])
