"""Replay the four weighted quadratic certificates and camera ledger."""
import sys,json,subprocess,gzip
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
def launch(folder,name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',here.parent/folder/(name+'.py'),*args],check=True)
def run(*args):
    launch(here.name,*args)
def quick():
    d=json.loads((here/'scale.json').read_bytes())
    assert F(d['k'])==F(301,1000)
    for cam in 'AB':
        for side,row in d[cam].items():
            x=F(row['center'])
            t=F(row['tau'])
            a=(F(row['direct'])+F(row['inverse']))/(4*F(d['k'])*t)
            b=sum(map(F,row['by_rank'].values()))
            assert set(map(int,row['by_rank']))==set(range(7,13))
            err=F(1,10**22)
            assert abs(a-F(row['band']))<=err and abs(b-F(row['other']))<=err
            assert abs(x+a+b+sum(map(F,row['known']))-F(row['actual_fourth']))<=err
    launch('density_tri_sharp','bound')
    launch('density_lag_review','assemble')
    run('joint_scale')
if __name__=='__main__':
    assert __debug__
    if '--full'in sys.argv or '--reuse'in sys.argv:
        flag='--full'if '--full'in sys.argv else '--reuse'
        j=sys.argv.index(flag)
        w,b=map(Path,sys.argv[j+1:j+3])
        if flag=='--full':
            launch('density_hist_extend','replay','--full',w,b,*(['--recontract']if '--recontract'in sys.argv else []))
        run('census')
        run('terms',w,b)
        read=lambda p:json.loads(gzip.decompress((p/'polar.json.gz').read_bytes()))
        assert read(w)==read(here)
        run('check',w,b)
    quick()
