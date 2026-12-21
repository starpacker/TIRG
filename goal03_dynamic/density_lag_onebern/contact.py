"""Replay every post-V channel not represented by the directed high-rank table."""
from pathlib import Path
import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
hereb=Path(__file__).resolve().parent
sys.path.insert(0,str(hereb.parent/'density_lag_oneouter'))
from nodes import *
import scipy.sparse as sparse
import lag_cost
def contacts(angular,rh,s,tag):
    row=np.load(rh/(tag+'.npz'))
    V=tuple(map(int,row['V']))
    N,A,K,P,R=decode(row['K'])
    L=row['L'][:,row['tags'][:,0]==7]
    # shape m=7 is the only possibility, and only the two specified drift types.
    reference=json.loads((adj/'pre.json').read_bytes())[tag]['terms']
    sel=np.flatnonzero((A==1)&(N+len(V)==7))
    G=row['G'][sel]
    out=[]
    for mask in range(1<<len(V)):
        lost=len(V)-mask.bit_count()
        if lost>=2:continue
        b=1+2*lost
        h=7-len(V)
        o=h-1+b
        scale=factorial(h)*factorial(o)/factorial(h-1)**2/h
        rows=[];cols=[];weights0=[]
        for j,pos in enumerate(sel):
            for shift,v in lag_cost.entry(V,mask,1,b,int(P[pos]),int(R[pos])).items():
                r0=int(K[pos])+shift
                assert 1<=r0<=63
                rows.append(r0-1);cols.append(j);weights0.append(v*scale)
        M=sparse.coo_matrix((weights0,(rows,cols)),shape=(63,len(sel))).tocsr()
        C=(M@G.reshape(len(sel),-1)).reshape(63,*G.shape[1:])
        probe=np.einsum('kti,kij,ktj->kt',L[mask],C,L[mask])
        value=np.linalg.norm(np.sqrt(np.maximum(0.,probe)),axis=0)@weights
        target=reference[str((7,h,1,b,mask))]
        np.testing.assert_allclose(value,target,rtol=1.e-7,atol=1.e-13)
        T=L[mask].reshape(63,3,10,-1)
        out.append(np.einsum('kaui,kij,kavj->auv',T,C,T,optimize=True))
    assert len(out)==1+len(V)
    assert set(tuple(map(int,k[1:-1].split(', ')))for k in reference if k.startswith('(7,') and
               (tuple(map(int,k[1:-1].split(', ')))[3]==1 or tuple(map(int,k[1:-1].split(', ')))[4]!=(1<<len(V))-1))=={
                   (7,7-len(V),1,1+2*(len(V)-b.bit_count()),b)for b in range(1<<len(V)) if len(V)-b.bit_count()<=1}
    return np.stack(out)
def main(ang,rh):
    q={}
    for s in 'ad':
        for tag in lag.parts(s):
            a=contacts(ang,rh,s,tag)
            print(s,tag,a.shape,float(np.max(abs(a))),flush=True)
            q[tag]=a.tolist()
    return q
if __name__=='__main__':
    d=main(Path(sys.argv[1]),Path(sys.argv[2]))
    p=hereb/'contacts.json'
    if '--store'in sys.argv:
        with p.open('x')as fp:json.dump(d,fp,separators=(',',':'));fp.write('\n')
    if p.exists():
        old=json.loads(p.read_bytes())
        for s in d:np.testing.assert_allclose(d[s],old[s],rtol=1.e-7,atol=1.e-13)
