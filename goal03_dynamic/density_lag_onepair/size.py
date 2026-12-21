"""Burnside counts before committing to any large time-grid emission."""
from pathlib import Path
import sys,os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
owner=Path(__file__).resolve().parent
sys.path.insert(0,str(owner.parent/'density_lag_onefive'))
from gram import *
@cache
def counts(op):
    # A fixed multiset includes all members of each cycle at equal multiplicity.
    seen=set()
    dev=21; side=2*dev+1
    coeff=np.zeros((8,side,side,side),dtype='i8')
    coeff[0,dev,dev,dev]=1
    for k in range(123):
        if k in seen:continue
        s=k;cycle=[]
        while s not in seen:
            seen.add(s);cycle.append(s);s=op[s]
        assert s==k
        w=tuple(f.ix[cycle].sum(axis=0))
        for j in range(len(cycle),8):
            coeff[j]+=np.roll(coeff[j-len(cycle)],w,axis=(0,1,2))
    return [[int(t)for t in coeff[(slice(None),)+tuple(dev-np.array(i))]]for i in f.root]
def sizing():
    out={}
    for m in (0,2):
        i=f.root[m]
        accum=np.array([counts(tuple(sym[g]))[m]for g in f.stab((i,))])
        assert (accum.sum(axis=0)%len(accum)==0).all()
        n=(accum.sum(axis=0)//len(accum)).tolist()
        out[f.abc[i]]=dict(count=n,all=accum.tolist(),mb30=[t*30*8/1e6 for t in n])
    print(out,flush=True)
    return out
if __name__=='__main__':
    rows=sizing()
    if '--store'in sys.argv:
        with (owner/'size.json').open('x',encoding='ascii')as g:json.dump(rows,g,indent=1);g.write('\n')
