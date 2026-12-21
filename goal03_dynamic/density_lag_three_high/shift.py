"""Exact high part identity. Probe the losses from direct norm prices."""
from pathlib import Path
import sys
stage=Path(__file__).resolve().parent
sys.path.insert(0,str(stage.parent/'density_lag_three_early'))
from early5 import *
from budget import gram as weighted
def arrays(E,timer):
    inp=np.load(tmp/(code(E)+'18.npz'))
    U2=inp['v2'];U3=inp['v3']
    ids=inp['h2']
    assert np.array_equal(ids,inp['h3'])
    d0=metrics(ids,z0(E))[0]
    return ids,U2,U3,d0
def direct_terms(E,ids,V):
    H=digest(ids,5)
    n,l,w=metrics(ids,z0(E))
    X=force();out={}
    for k,s in [(4,3),(5,2),(5,3)]:
        J=H[n==k,-k:]
        scal=w[n==k]*(X[s,J]*q[J]/1000.).sum(axis=1)
        out[k,s]=weighted(V[n==k],scal)*comb(k+s-1,s)
    return out
def subject(T,B):
    A=np.zeros((8,len(T)))
    for (k,s),M in B.items():
        A[k+s-1]+=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',T,M,T)))
    return A
def report(E,time):
    ids,U2,U3,d=arrays(E,time)
    T=time.assignment(E)
    M0=direct_terms(E,ids,U2)
    q3=direct_terms(E,ids,U3)
    q23=direct_terms(E,ids,U2+U3)
    N=f.Nodes(10)
    fees0={}
    for tag,M in [('prior',M0),('next',q3),('sum',q23)]:
        values={};tot=np.zeros(8)
        for t,W in T.items():
            v=subject(W,M)
            fees1=direct(*key(t.replace('-','/')),v**2)
            values[t]=fees1.tolist()
            tot+=v@N.w
        fees0[tag]=dict(n2=tot.tolist(),charge=aggregate(values,lambda _:True))
    return fees0
def run():
    N=Time(18);full={}
    for E in selected():
        ans=report(E,N)
        full[code(E)]=ans
        print(code(E),[(k,v['n2'][-2:],v['charge']['total'])for k,v in ans.items()],flush=True)
    return full
if __name__=='__main__':
    m=run()
    path=stage/'shift.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(m,g,indent=1);g.write('\n')
    else:
        old=json.loads(path.read_bytes())
        for k,t in m.items():
            for name,d in t.items():np.testing.assert_allclose(d['charge']['matrix'],old[k][name]['charge']['matrix'],rtol=2e-7)
