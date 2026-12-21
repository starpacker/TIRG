"""Recreate an on-disk fixed lag trial and replay independent checks. No simulations."""
from pathlib import Path
import json,gzip,sys,shutil,subprocess,numpy as np,hashlib
here=Path(__file__).resolve().parent
def call(k,*args):
    print(k,flush=True)
    return subprocess.check_output([sys.executable,'-B','-X','utf8',here.parent/(k+'.py'),*args])
def stream(band,work):
    sys.path.insert(0,str(here.parent/'density_phase_crosscheck'))
    import stream as api
    z=json.loads(gzip.decompress((here/'grids.json.gz').read_bytes()))
    with api.library()as lib:
        api.check_rows(lib,band,work,z)
        api.check_matrix(lib,band,z)
def main():
    assert __debug__
    if '--full'in sys.argv:
        w=Path(sys.argv[sys.argv.index('--full')+1])
        w.mkdir(exist_ok=False)
        shutil.copyfile(here/'trial.npz',w/'solution.npz')
        with np.load(w/'solution.npz')as t:
            with (w/'lag_x.npy').open('xb')as fp:np.save(fp,t['c'])
        from static_lag import gr,create
        with gr.library('../density_phase_lag/shift')as a:
            keys,v,_=create(a)
        with (w/'lag.npz').open('xb')as fp:np.savez(fp,keys=keys,grid=v)
        call('density_phase_lag/low',w)
        for n in ('7','8'):
            ans=json.loads(call('density_phase_lag/trace_lag',w,n))
            expected=json.loads((here/('rank'+n+'.json')).read_bytes())
            assert ans==expected
        if '--band'in sys.argv:band=Path(sys.argv[sys.argv.index('--band')+1])
        else:
            band=w/'band'
            band.mkdir()
            subprocess.run([sys.executable,'-B','-X','utf8','-c',
               "import sys;from pathlib import Path;sys.path.insert(0,sys.argv[1]);from verify import large;large(Path(sys.argv[2]))",
               here.parent/'density_high',band],check=True)
        call('density_phase_lag/high',w,band)
        stream(band,w)
    if '--stream'in sys.argv:
        stream(*map(Path,sys.argv[sys.argv.index('--stream')+1:][:2]))
    with np.load(here/'trial.npz')as x:
        assert hashlib.sha256(x['c'].tobytes()).hexdigest()==json.loads((here/'low.json').read_bytes())['solution_sha256']
    call('density_phase_reverse/audit')
    print(json.loads(call('density_phase_lag/charge'))['H'])
if __name__=='__main__':main()
