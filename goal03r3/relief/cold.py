"""Cold independent integer reconstruction. Keep old data inaccessible until comparison."""
import sys,os,tempfile,hashlib
from pathlib import Path
import rows
from rows import np
def recompute(where):
    # Rebuild the C helper from source. The old table is not needed by this code.
    rows.frozen()
    temp,fn=rows.gear.prepare()
    for j in range(256):
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([5077431450911031008112272009,j])))
        total=np.zeros(367,dtype=np.int64)
        checksum=hashlib.sha256()
        for i in range(128):
            X=rows.field(rng,512)
            p,w=rows.trial(X,fn)
            # Binary search independent of the original searchsorted side convention.
            y=(w+1e-8+1e-8*abs(w))*100
            left=np.zeros(512,dtype=np.int64)
            right=np.full_like(left,367)
            for k in range(9):
                mid=(left+right)//2
                test=y>=rows.thresholds[np.maximum(0,mid-1)]
                left=np.where(test,mid,left)
                right=np.where(test,right,mid)
            index=left
            # left is the count <= y, including 0 when w is below all thresholds.
            a=(p+1e-8)*(1<<34)
            val=-np.floor(-a).astype(np.int64)
            mass=np.bincount(index,weights=val,minlength=367)
            assert mass.sum()==val.sum() and mass.max()<2**53
            total+=mass.astype(np.int64)
            checksum.update(np.column_stack((index,val)).astype('<i8').tobytes())
        np.savez(where/f'{j}.npz',hist=total,sha=checksum.hexdigest())
        if j%32==31:print('recomputed',j+1,flush=True)
def run():
    with tempfile.TemporaryDirectory(prefix='tirg_relief_check_') as d:
        work=Path(d)
        recompute(work)
        with np.load(rows.here/'law.npz') as table:
            for j in range(256):
                with np.load(work/f'{j}.npz') as a:
                    assert np.array_equal(a['hist'],table['hist'][j])
                    assert a['sha']==table['sha'][j]
        print('integer histograms and row checksums identical for all 256 blocks')
if __name__=='__main__':run()
