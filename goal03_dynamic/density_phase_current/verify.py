"""Fixed-trial replay. Use a fresh work directory to regenerate the raw streams."""
from pathlib import Path
import subprocess,sys,json,hashlib,shutil,numpy as np
here=Path(__file__).resolve().parent
def run(k,*args):
    print(k,flush=True)
    return subprocess.check_output([sys.executable,'-B','-X','utf8',here.parent/(k+'.py'),*args])
def main():
    assert __debug__
    with np.load(here/'trial.npz')as t:
        assert hashlib.sha256(t['c'].tobytes()).hexdigest()==json.loads((here.parent/'density_phase_lowround/checked.json').read_bytes())['solution_sha256']
    run('density_phase_audit/counts')
    run('density_phase_time/verify')
    run('density_phase_time/transfer')
    run('density_phase_time/spectral')
    if '--full'in sys.argv:
        w=Path(sys.argv[sys.argv.index('--full')+1])
        w.mkdir(exist_ok=False)
        shutil.copyfile(here/'trial.npz',w/'solution.npz')
        run('density_phase_audit/audit',w)
        run('density_phase_lowround/check',w)
        for n in ('7','8'):
            check=json.loads(run('density_phase_current/spool',w,n))
            assert json.loads((here/('cross'+n+'.json')).read_bytes())==check
        if '--band'in sys.argv:band=Path(sys.argv[sys.argv.index('--band')+1])
        else:
            band=w/'band'
            band.mkdir()
            subprocess.run([sys.executable,'-B','-X','utf8','-c',
               "import sys;from pathlib import Path;sys.path.insert(0,sys.argv[1]);from verify import large;large(Path(sys.argv[2]))",
               here.parent/'density_high',band],check=True)
        run('density_phase_current/grids',w,band)
    print(json.loads(run('density_phase_current/bounds'))['J_c_micro'])
if __name__=='__main__':main()
