"""Integrity and offline checks, opt-in data replay. Run inside experimental_test."""
import argparse,hashlib,json,math,os,re,shutil,subprocess,sys,tempfile
from pathlib import Path

BASE=Path(__file__).resolve().parent
os.chdir(BASE)
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'

def verify_files():
    rows=Path('SHA256SUMS').read_text().splitlines()
    for line in rows:
        h,p=line.split('  ',1)
        assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
    for p in BASE.glob('*.md'):
        for name in re.findall(r'\]\(([^)\n]+)\)',p.read_text()):
            if '://' not in name and not name.startswith('#'):
                assert (BASE/name.split('#')[0]).exists(),(p,name)
    print('checked file digests:',len(rows),flush=True)

def match(a,b,where=''):
    if isinstance(a,dict):
        assert a.keys()==b.keys(),where
        for k in a:match(a[k],b[k],where+'/'+k)
    elif isinstance(a,list):
        assert len(a)==len(b),where
        for i,(v,w) in enumerate(zip(a,b)):match(v,w,where+'/'+str(i))
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=1e-8,rel_tol=1e-10),(where,a,b)
    else:
        assert a==b,(where,a,b)

def check(path,orig):
    if path.suffix=='.json':match(json.loads(orig.read_text()),json.loads(path.read_text()),orig.name)
    else:assert orig.read_bytes()==path.read_bytes(),path.name
    print('verified',orig.name,flush=True)

def tests():
    for name in ['abstract_check','odd_audit_check','e_audit_check','distance']:
        s=subprocess.check_output([sys.executable,name+'.py'])
        assert s==Path(name+'.txt').read_bytes(),name
    print('3 data-free audits and one empirical distance proof reproduced',flush=True)
    with tempfile.TemporaryDirectory() as temp:
        folder=Path(temp)
        for name in ('adaptive.json','nord.json'):
            shutil.copy(Path('out')/name,folder/name)
        subprocess.run([sys.executable,'figure.py',temp],check=True)
        check(folder/'motor.svg',Path('out/motor.svg'))

def replay(args):
    cache=args.data.resolve()
    cache.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        out=root/'out'
        out.mkdir()
        (root/'data').symlink_to(cache,target_is_directory=True)
        for src in BASE.iterdir():
            if src.suffix in ('.py','.cpp'):shutil.copy(src,root/src.name)
        def run(name,*params):
            res=subprocess.run([sys.executable,'-B',name+'.py',*map(str,params)],
                   cwd=root,stdout=subprocess.PIPE,check=True)
            print('completed',name,*params,flush=True)
            return res.stdout
        for g in ('live','de'):
            run('frozen',g)
            run('extract',g)
        run('diagnose')
        run('passive')
        run('sectors')
        run('motors','nord')
        run('motors','video')
        assert b'PASS:' in run('motor_audit')
        run('timing')
        run('adaptive')
        run('all_windows')
        run('other_lags')
        run('inertial')
        run('passive_limit')
        run('figure')
        run('bearing')
        if args.optics:
            s=run('rieu_units','--data','data','--cache',args.optics.resolve(),'--verify-source','--screen-fixed')
            match(json.loads(Path('rieu_units.json').read_text()),json.loads(s),'rieu_units')
        if args.movies:
            subprocess.run(['g++','-O3','-std=c++17','-fPIC','-shared','moments.cpp','-o','moments.so'],
                           cwd=root,check=True)
            for g in ('live','de'):
                run('pixels',g,'--jobs',args.jobs)
        else:
            for g in ('live','de'):
                shutil.copy(Path('out')/(g+'_pixels.csv'),out/(g+'_pixels.csv'))
            print('using deposited pixel scores, not replaying AVIs')
        run('paired')
        archived={p.name for p in Path('out').iterdir() if p.is_file() and not p.name.endswith('_grid.json')}
        produced={p.name for p in out.iterdir() if not p.name.endswith('_grid.json')}
        assert produced==archived,produced^archived
        for name in sorted(archived):
            check(out/name,Path('out')/name)
        print('current outputs verified:',len(archived),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    p.add_argument('--data',type=Path,default=Path('data'))
    p.add_argument('--movies',action='store_true')
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--optics',type=Path,metavar='CACHE')
    a=p.parse_args()
    if not __debug__:raise RuntimeError('assertions required')
    verify_files()
    tests()
    if a.replay or a.movies or a.optics:replay(a)
