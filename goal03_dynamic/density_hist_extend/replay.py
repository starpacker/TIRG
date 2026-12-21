"""Replay cached signs, joint fourth-moment inequalities and independent cross-checks."""
import sys,json,subprocess,shutil,hashlib
from pathlib import Path
from fractions import Fraction as F
home=Path(__file__).resolve().parent
def call(name,*args):
    return subprocess.run([sys.executable,'-B','-X','utf8',home/(name+'.py'),*args],check=True)
def quick():
    d=json.loads((home/'checked.json').read_bytes())
    for key in [*d['A'].values(),*d['B'].values(),d['null']]:
        b=F('43.27802432937124');k=F('.357');a=144*k-b
        t=F(key['tau'])
        x=(F(key['direct'])+F(key['inverse']))/(4*k*t)
        y=sum(map(F,key['known_squares']))/(4*a*t)
        z=t*(F(key['remaining7'])+F(key['remaining8_12']))/(4*a)
        e=F(2,10**23)
        for h,g in zip((x,y,z),('band','known','outside')):
            assert abs(h-F(key[g]))<e
        if 'actual_fourth'in key:
            assert abs(x+y+z+F(key['center'])-F(key['actual_fourth']))<e
        else:assert not z and abs((x+y)/a-F(key['density_distance'])**2)<e
    print('all five quadratic forms cross-checked')
    call('movies')
if __name__=='__main__':
    assert __debug__
    if '--full'in sys.argv:
        i=sys.argv.index('--full')
        w,b=map(Path,sys.argv[i+1:i+3])
        w.mkdir(exist_ok=False)
        for c in 'AB':shutil.copyfile(home/(c+'.json.gz'),w/(c+'.json.gz'))
        if '--recontract'in sys.argv:call('projected',w,'20,18,18,18,16,16','AB')
        call('below',w)
        call('affine',w)
        call('incoming',w,b)
        call('receipt',w,b)
        call('audit',w,b)
    quick()
