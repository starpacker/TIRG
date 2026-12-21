"""Fast rational replay, small independent test, optional all-support arithmetic."""
import json,sys,subprocess,os,tempfile
from pathlib import Path
here=Path(__file__).resolve().parent
assert __debug__
def command(tool,*args):
    return [sys.executable,'-B','-X','utf8',str(here/(tool+'.py')),*args]
def compare(tool,name,*args):
    x=json.loads(subprocess.check_output(command(tool,*args)))
    assert x==json.loads((here/(name+'.json')).read_bytes()),name
    print(name,'OK',flush=True)
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    compare('../density_full_drift/enclose','../density_full_drift/enclosed')
    compare('enclose_end','bounded')
    if '--small'in sys.argv:compare('direct_slots','direct_slots')
    if '--work'in sys.argv:
        d=Path(sys.argv[sys.argv.index('--work')+1]).resolve()
        with tempfile.TemporaryDirectory(prefix='tirg-all-end-')as work:
            w=Path(work)
            import shutil
            g=w/'gradientB'
            if (d/'gradientB').exists():shutil.copyfile(d/'gradientB',g)
            else:compare('../density_full_mark/gradient','../density_full_mark/gradient',d,g)
            shutil.copyfile(d/'b8',w/'b8')
            compare('eight','eight',g,w/'terminal8')
            compare('backward','backward',w)
            subprocess.check_call(command('overlap',g,w))
            for f in range(3,8):
                name=f'face{f}.json'
                assert json.loads((w/name).read_bytes())==json.loads((here/name).read_bytes())
                print(name,'OK',flush=True)
