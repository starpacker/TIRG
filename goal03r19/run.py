"""Fixed-size independent static integrations. Never advances the physical process."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from time import perf_counter
import numpy as np
import joint as J
import top,sys,hashlib
base=Path(__file__).resolve().parent
# 384 batches of 4096 for real, 56 for holomorphic
sizes=(384,56)
chunk=4096
def generate(task):
    kind,r=task
    dst=workspace/f'{kind}_{r:03}.npy'
    if dst.exists():
        return task
    rng=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(kind,r)))
    def sample():
        if kind:return top.sample(rng,32,9,6)
        return J.all_data(J.gaussian(rng,32),9,6,4.5)
    Y=np.vstack([sample() for _ in range(chunk//32)])
    assert Y.shape==(chunk,2 if kind else 5) and np.isfinite(Y).all()
    assert (Y[:,-2:]>=0).all()
    tmp=dst.with_suffix('.tmp.npy')
    np.save(tmp,Y)
    tmp.replace(dst)
    return task
seed=int((base/'seed.txt').read_text('utf-8-sig').strip(),16)
workspace=Path(os.getenv('TEMP','/tmp'))/('tirg19_'+str(seed)[:18])
def validate():
    for line in (base/'freeze.sha256').read_text().splitlines():
        h,name=line.split()
        assert hashlib.sha256((base.parent/name).read_bytes()).hexdigest()==h
def main(processes):
    from multiprocessing import Pool
    validate()
    t=perf_counter()
    workspace.mkdir(exist_ok=True)
    with Pool(processes) as pool:
        for kind in (1,0):
            tasks=[(kind,j) for j in range(sizes[kind])]
            for i,res in enumerate(pool.imap_unordered(generate,tasks)):
                if i%8==7: print('kind chunks elapsed',kind,i+1,perf_counter()-t,flush=True)
            y=np.vstack([np.load(workspace/f'{kind}_{j:03}.npy') for _,j in tasks])
            name=base/('high.npy' if kind else 'real.npy')
            if name.exists():np.testing.assert_allclose(y,np.load(name),rtol=1.e-8,atol=1.e-12)
            else:np.save(name,y)
            print(name,'mean',y.mean(0),'seconds',perf_counter()-t,flush=True)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 8)
