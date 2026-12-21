"""Reproduce the reflected-source screens in fresh processes to isolate upstream paths."""
from pathlib import Path
from fractions import Fraction as F
import argparse,sys,json,subprocess,os
desk=Path(__file__).resolve().parent
def run(name,args=()):
    print(name,*args,flush=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    v=subprocess.run([sys.executable,'-B','-X','utf8',desk/name,*args],env=env,
            encoding='utf-8',stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if v.returncode:raise RuntimeError(v.stdout)
def verify(args):
    def load(p):return json.loads((desk/p).read_bytes())
    # Conditional only on the archived input bins, not an error check of upstream floats.
    for name in ('insert.json','channels.json','replace.json'):
        x=load(name)
        assert x['energy_sha256']==load('insert.json')['energy_sha256']
        assert F(x['joint']['total'])>F(x['marked']['total'])>0
    run('dual.py',[]if not args.quick else ['--quick'])
    run('oriented_audit.py')
    if args.work:run('directed.py',[args.work])
    if args.quick:return
    run('audit.py')
    run('audit.py',['--full'])
    run('schur.py')
    run('schur.py',['--full'])
    for name in ['blocks','counts','translate','insert_price','channels','replace']:
        run(name+'.py')
    if args.all:
        run('pilot.py')
        run('angular.py')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--work',type=Path)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--quick',action='store_true')
    mode.add_argument('--all',action='store_true')
    verify(parser.parse_args())
    print('Passed. These are conditional norm tests and interpolant diagnostics only.')
