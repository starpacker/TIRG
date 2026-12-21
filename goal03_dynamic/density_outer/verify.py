"""Replay the outer-density proof, optionally rebuilding the upstream matrix and old source."""
from pathlib import Path
import os,sys,tempfile,subprocess,json
here=Path(__file__).resolve().parent
assert __debug__
def run(*args):
    env=os.environ.copy()
    for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:env[name]='1'
    proc=subprocess.run([sys.executable,'-B','-X','utf8',*map(str,args)],env=env,stdout=subprocess.DEVNULL,check=True)
    print('Passed',Path(args[0]).name,flush=True)
def audit(space,old):
    for name in ('signed','affine','combine','joint','zero'):
        run(here/(name+'.py'),space,*([old]if name in ('combine','joint','zero')else[]))
if __name__=='__main__':
    run(here.parent/'density_small_k'/'direct.py')
    for name in ('outer','bins','tail','weighted'):run(here/(name+'.py'))
    if '--reuse'in sys.argv:
        k=sys.argv.index('--reuse')
        audit(*map(Path,sys.argv[k+1:k+3]))
    elif '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-outer-')as tmp:
            old,space,dest=[Path(tmp)/n for n in ('old','space','dest')]
            for folder in old,space,dest:folder.mkdir()
            run('-c',"from pathlib import Path;import sys;sys.path.insert(0,sys.argv[1]);import verify;verify.large(*map(Path,sys.argv[2:]))",
                here.parent/'density_reprice',old,space,dest)
            audit(space,dest)
    else:print('Saved matrix responses only. Pass --reuse or --full to recheck matrix products.')
    result=json.loads((here/'zero.json').read_bytes())['combined']
    print('Selected nonconstant terms only',result['lower'],result['upper'])
