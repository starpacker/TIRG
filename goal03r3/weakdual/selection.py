"""Persist exact optional decisions or replay them after the base tail run.
No new direction law. Uses only the prespecified centers and indices.
"""
from pathlib import Path
import sys
from hashlib import sha256
import numpy as np
import supplement as s

here=Path(__file__).resolve().parent
out=here/'selection.npz'
def digest(a):return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def records():
    with np.load(here/'upper.npz') as z:before=z['sha']
    with np.load(here/'supplement.npz') as z:after=z['sha']
    blocks=np.flatnonzero(before!=after)
    assert 0<len(blocks)<=5
    return blocks,before[blocks],after[blocks]
def save():
    assert not out.exists()
    parts,before,after=records()
    rows=np.full((len(parts),6),-1,np.int64)
    dirs=np.full(rows.shape,'',dtype='U64')
    caps=[];dig=[]
    for i,j in enumerate(parts):
        with np.load(s.name(int(j),True)) as z:
            assert after[i]==z['sha'] and z['j']==j
            n=len(z['rows'])
            assert 0<n<=6
            rows[i,:n]=z['rows']
            dirs[i,:n]=z['directions']
            caps.append(float(z['bmax']))
            dig.append(digest(z['top']))
    np.savez_compressed(out,blocks=parts,original=before,updated=after,top=dig,rows=rows,
                        bmax=caps,directions=dirs)

def check(cold):
    parts,before,after=records()
    if cold:tmp,fn=s.prepare(simd=True)
    with np.load(out) as z:
        assert np.array_equal(parts,z['blocks'])
        assert np.array_equal(before,z['original'])
        assert np.array_equal(after,z['updated'])
        assert np.all(z['bmax']==2.5)
        for i,j in enumerate(parts):
            use=z['rows'][i]>=0
            rows=z['rows'][i,use]
            dirs=z['directions'][i,use]
            assert max(rows)<s.BLOCK and len(set(rows))==len(set(dirs))==len(rows)
            assert all(len(str(a))==64 for a in dirs)
            print('supplemental decision',int(j),*[int(k) for k in rows],flush=True)
            if not cold:continue
            # Reconstruct this whole base block and verify its original row hash.
            x,y,u=s.recover(int(j),fn)
            for row,checksum in zip(rows,dirs):
                v,key=s.recheck(fn,x[row],y[row],int(j),int(row),2.5,u[row])
                assert key==checksum and (v<=u[row,:s.ncols]).all()
                u[row,:s.ncols]=v
            assert digest(u)==after[i]
            u.partition(len(u)-128,axis=0)
            assert digest(np.sort(u[-128:],axis=0))==z['top'][i]
            print('cold match: all base prices, added directions, adjusted top',int(j),flush=True)
    if cold:s.close(tmp,fn)

if __name__=='__main__':
    if '--save' in sys.argv:save()
    check('--cold' in sys.argv)

