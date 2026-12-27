"""Exact targeted ψ1 coefficient intervals from already completed six canonical M1 pieces."""
from certify_fixed_witness_M1_scalar_finish import *
def run33():
    t=time.time();files=sorted(dst.glob('w*.json'));assert len(files)==6
    C={}
    for p in files:
       z=json.loads(p.read_text())
       for w,l,h in z['C']:addto(C,tuple(w),(l,h))
    kk=np.array(M.keys);rot=np.array([[M.idx[tuple(k)]for k in kk[:,p]*s]for p in permutations(range(3))for s in product([-1,1],repeat=3)])
    @lru_cache(maxsize=25000)
    def orb(w):
       v={tuple(sorted(g[list(w)]))for g in rot};return min(v),len(v)
    B=Basis();ix0={tuple((tuple(k),j)for k,j in w):i for i,w in enumerate(B.orbits)};W=Duhamel(RefChain(.001));weights=defaultdict(R)
    for modes,pat,w in W.weights:
        k,s=canon([tuple(i)for i in modes],list(map(int,pat)))
        if s:weights[ix0[k]]+=2*R(w)*s
    for j,v in weights.items():
       ori=[M.idx[tuple(k)]for k in B.W[j]];ix=tuple(sorted(ori))
       e1=expr(sum(qi[k]*int(t)for k,t in zip(ori,B.T[j])),1);e2=expr(sum(qi[k]*int(t)for k,t in zip(ori,B.R[j])),1)
       p=scale(minus(e1,e2),I(v/(2*sum(QQ[k]for k in ix))))
       for u,c in actC(ix):addto(C,orb(u)[0],scale(p,c))
    c0=C.pop((),ZERO);assert c0[0]<=0<=c0[1];P={w:divr(v,sum(QQ[k]for k in w))for w,v in C.items()}
    with open(here/'canonical_psi1_interval.dat','w')as f:
       for w,a in P.items():
          _,m=orb(w);f.write(f'{len(w)} {m} {a[0]} {a[1]} '+ ' '.join(map(str,w))+'\n')
    out=dict(scope='exact scalar canonical psi1 interval coefficient receipt',n=len(P),constant_interval=list(c0),maxwidth=max((v[1]-v[0])/D for v in P.values()),elapsed=time.time()-t)
    (here/'canonical_psi1_interval.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run33()
