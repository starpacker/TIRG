"""Cold re-evaluation of 03R.22. No import or merge of previous upper prices."""
from pathlib import Path
from datetime import datetime, timezone
import tempfile, os, sys, shutil, subprocess, hashlib, json

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
REV='a260a2e4e4c2ee398c1d2bcb80914a3c4ab1bff0'
CODE={
    13:'exact couple powers orthogonal shell projection',
    14:'screen matrix',
    15:'probe mixed',
    16:'fast',
    18:'local',
    21:'hess diss price force major deriv tensors combine priceshift evaluate sup edge freeze.sha256 seed.txt freeze.md',
    22:'nodes sharp high audit bound.c calc cert solver freeze.sha256 seed.txt freeze.md',
}
paths=[f'goal03r{k}/'+(s if '.' in s else s+'.py') for k,v in CODE.items() for s in v.split()]

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    if sys.flags.optimize:raise ValueError('Do not disable assertions')
    if os.name=='nt':
        import ctypes
        if not ctypes.windll.kernel32.SetProcessAffinityMask(ctypes.c_void_p(-1),31):
            raise OSError('Could not constrain CPU affinity')
    else:
        os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:5]))
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    stage=Path(tempfile.mkdtemp(prefix='tirg22_cold_')).resolve()
    sys.stdout.reconfigure(line_buffering=True)
    print('work',stage,'pid',os.getpid())
    script=stage/'goal03r22'
    env=dict(os.environ)
    for k in ('TIRG22_LEGACY','PYTHONPATH','PYTHONOPTIMIZE','PYTHONHOME','PYTHONSTARTUP'):
        env.pop(k,None)
    for k in ('TEMP','TMP','TMPDIR'):
        env[k]=str(stage)
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[k]='1'
    for f in paths:
        p=stage/f
        p.parent.mkdir(exist_ok=True)
        p.write_bytes(subprocess.check_output(['git','cat-file','blob',REV+':'+f],cwd=ROOT))
    assert not list(stage.rglob('*.np*'))
    inputs={f:digest(stage/f) for f in paths}
    print('sources',json.dumps(inputs,sort_keys=True))
    print('start fresh',datetime.now(timezone.utc),'revision',REV,sys.version)
    def run(*args):
        p=subprocess.Popen(args,env=env,cwd=stage)
        print('child',p.pid,*args,datetime.now(timezone.utc))
        if p.wait():raise RuntimeError(args)
    def py(name,*args):
        run(sys.executable,'-X','utf8','-B','-u',str(script/(name+'.py')),*args)

    py('nodes','5')
    py('sharp')
    py('high')
    compiler=([str(zig),'cc'] if zig.exists() else [os.environ.get('CC','cc')])
    target=stage/('bound22a.dll' if os.name=='nt' else 'bound22a.so')
    assert not target.exists()
    run(*compiler,'--version')
    run(*compiler,'-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(script/'bound.c'),'-o',str(target),'-lm')
    assert not list(stage.rglob('*.npz'))
    py('calc','1','5','1500','9')
    py('audit')
    py('cert')
    outputs={name:digest(script/name) for name in ['static.npy','sharp.npy','high.npy','strong.npz']}
    assert inputs=={f:digest(stage/f) for f in paths}
    print('cold complete',datetime.now(timezone.utc),json.dumps(outputs))
    # Keep all three large fields under the fresh work directory only.
    if not (HERE/'strong.npz').exists():
        shutil.copyfile(script/'strong.npz',HERE/'strong.npz')
    (stage/'complete.json').write_text(json.dumps(dict(inputs=inputs,outputs=outputs,binary=digest(target)),indent=2))

if __name__=='__main__':
    main()
