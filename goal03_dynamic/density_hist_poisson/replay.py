"""Check the fixed signed stationary corrections or reconstruct from a fresh working folder."""
import sys,subprocess,json,shutil
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
def run(name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',here/(name+'.py'),*args],check=True)
def quick():
    data=json.loads((here/'checked.json').read_bytes())
    for cam in 'AB':
        for row in data[cam].values():
            beta=F(row['beta'])
            a,b=F(row['center'])+F(row['inside'][1]),F(row['inside'][2])
            a+=sum(F(r[1])for r in row['high'].values())
            b+=sum(F(r[2])for r in row['high'].values())
            assert a<0<b and 0<beta<=2
            assert abs(a-F(row['linear']))<F(5,10**24)
            assert abs(b-F(row['quadratic']))<F(4,10**24)
            z=F(row['base'])+beta*(a+beta*b)
            assert abs(z-F(row['actual_fourth']))<F(3,10**23)
    run('joint')
if __name__=='__main__':
    assert __debug__
    if '--full'in sys.argv:
        i=sys.argv.index('--full')
        work,folder=map(Path,sys.argv[i+1:i+3])
        folder.mkdir(exist_ok=False)
        shutil.copyfile(here/'low.npz',folder/'low.npz')
        run('exact',work,folder)
        run('high',work,folder,'7','8')
        run('price',work,folder)
        for name in ('exact','high7','high8','checked'):
            v=name+'.json'
            assert json.loads((folder/v).read_bytes())==json.loads((here/v).read_bytes())
    quick()
