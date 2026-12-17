"""Rebuild the predeclared static summary in a separate directory, then compare.
Reads no prior empirical prices until the complete table has been formed.
For a same-device replay use the default backend. --probe compares only already
prescribed inputs, using independent CPU, FFT and scalar trial calculations.
"""
import sys,tempfile
from pathlib import Path
import sample
from sample import np,root

def probe():
    from device_profile import Device
    env=Device(512)
    clean,fn=sample.prepare()
    try:
        err=np.zeros(6)
        maxprice=0
        for j in (0,15,256,433,511,512,777,888,1023):
            rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([sample.seed,j])))
            x,y=sample.pair(rng,512)
            table,t=env(x,y)
            c=fn(x,y)
            u=sample.trials(x)
            basic=sample.checkdirect(x[:24],y[:24])
            assert np.allclose(c[:24],basic,rtol=1e-10,atol=1e-10)
            a=sample.profile(x,table,trial=t)
            b=sample.profile(x,c,trial=u)
            assert np.all(np.isfinite(a)) and np.all(np.isfinite(b))
            err=np.maximum(err,abs(table-c).max(0))
            maxprice=max(maxprice,abs(a-b).max())
        print('component and price disagreements',*map(float,err),float(maxprice))
        assert max(err)<1e-9 and maxprice<1e-9
    finally:clean()

def run():
    from device_profile import Device
    env=Device(sample.size)
    with tempfile.TemporaryDirectory(prefix='tirg_cold_profile_') as path:
        sample.folder=Path(path)
        sample.root=sample.folder
        for j in range(1024):
            sample.part(j,env,True)
            if j+1 in sample.levels:sample.merge(j+1)
        for n in sample.levels:
            f=f'joint_{n}.npz'
            with np.load(root/f) as a,np.load(Path(path)/f) as b:
                assert set(a.files)==set(b.files)
                for name in a.files:assert np.array_equal(a[name],b[name]),(n,name)
            print('independent directory, all archived arrays matched',n,flush=True)

if __name__=='__main__':
    sample.verify()
    assert sys.argv[1:] in ([],['--probe'])
    probe() if '--probe' in sys.argv else run()
