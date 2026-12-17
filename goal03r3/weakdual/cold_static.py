"""Cold recomputation from pinned seeds in an independent source and data tree.
Use --run for a pristine tree, --resume after interruption, --compare to
inspect completed outputs. Inputs to all computations exclude archived NPZs.
"""
from pathlib import Path
import tempfile, sys, os, shutil, subprocess, time
from hashlib import sha256
here=Path(__file__).resolve().parent
root=here.parents[1]
cold=Path(tempfile.gettempdir()).resolve()/'tirg_weakdual_rebuild_02'
cache=cold/'cache'
data=cache/'tirg_weakdual_01'
copy=cold/'goal03r3/weakdual'
names=['goal03r15/probe.py','goal03r18/local.py']
for folder,files in {
    'bridge':'batch.py pilot.py terms.py force.py force.c',
    'duality':'odd.py',
    'adjoint':'compare.py ibp.py cube.py',
    'clock':'normal.py',
    'pupil/audit':'symmetric_forward.py heat_profile.py',
    'weakdual':'''weakline.py weakline.cpp lanes.cpp weakprobe.py full.py galerkin.py fixed.py
    longrun.py center.py center.frozen mstat.py supplement.py selection.py receipt.py
    transport.py layers.py certificate.py ball_moment.py m_shift.py
    freeze.md arithmetic.md freeze.sha256 arith.sha256''',
}.items():
    names.extend('goal03r3/'+folder+'/'+f for f in files.split())
def now():return time.strftime('%Y-%m-%d %H:%M:%S')
def init():
    cold.mkdir()
    cache.mkdir()
    for name in names:
        target=cold/name
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(root/name,target)
    exe=cold.parent/'tirg22zig/ziglang'
    if (exe/'zig.exe').exists():
        new=cache/'tirg22zig/ziglang'
        new.parent.mkdir()
        # The compiler contains no scores or prior samples.
        try:new.symlink_to(exe,target_is_directory=True)
        except OSError:shutil.copytree(exe,new)
    assert not list(copy.glob('*.npz')) and not data.exists()

def inputs():
    for name in names:assert (cold/name).read_bytes()==(root/name).read_bytes(),name
    print(now(),'isolated sources matched',len(names),flush=True)
def run():
    inputs()
    env=dict(os.environ,TEMP=str(cache),TMP=str(cache),TMPDIR=str(cache),
             OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
             PYTHONUTF8='1',PYTHONPATH='')
    def execute(name,*args):
        print(now(),'begin',name,*args,flush=True)
        with (cold/(name+'.log')).open('ab') as fout:
            subprocess.run([sys.executable,'-B','-u','-X','utf8',name,*map(str,args)],
                        cwd=copy,env=env,stdout=fout,stderr=subprocess.STDOUT,check=True)
        print(now(),'end',name,flush=True)
    execute('receipt.py','--pre')
    execute('longrun.py','formal',3)
    execute('center.py','formal',3)
    if not (copy/'m_counts.npz').exists():execute('mstat.py','--compute')
    n=5-len(list(data.glob('supp_???.npz')))
    assert 0<=n<=5
    if n:execute('supplement.py','formal',n,'2.5',6)
    else:execute('supplement.py','merge')
    if not (copy/'selection.npz').exists():execute('selection.py','--save')
    else:execute('selection.py')
    execute('receipt.py','--blocks','--full')
    execute('m_shift.py')
    (cold/'completed.txt').write_text(now(),encoding='ascii')
def compare():
    import numpy as np
    assert (cold/'completed.txt').exists()
    for name in ('upper','main','m_counts','supplement','selection'):
        f=name+'.npz'
        # This is the only access to archived statistics. No elementwise minima.
        with np.load(copy/f) as a,np.load(here/f) as b:
            assert set(a.files)==set(b.files)
            for key in a.files:assert np.array_equal(a[key],b[key]),(name,key)
        print('cold archive',f,sha256((copy/f).read_bytes()).hexdigest(),'all fields matched')
    print((cold/'m_shift.py.log').read_text(encoding='utf-8').splitlines()[-1])
if __name__=='__main__':
    assert len(sys.argv)==2 and sys.argv[1] in ('--run','--resume','--compare')
    print(now(),cold,flush=True)
    if sys.argv[1]=='--run':init()
    if sys.argv[1]!='--compare':run()
    compare()

