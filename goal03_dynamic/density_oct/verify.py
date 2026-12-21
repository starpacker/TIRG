"""Replay the full stationary octet block and its outgoing coefficients."""
from pathlib import Path
import tempfile,sys
s8=Path(__file__).resolve().parent
sys.path.insert(0,str(s8.parent/'free_mean'))
from replay import *
def build(w):
    for code,output in [('generate','basis'),('edges','edges'),('six','six'),('force','force')]:
        check('density_oct/'+code,'density_oct/'+output,w)
    for code,name in [('lift6','lifted'),('rhs8','checked')]:
        check('density_oct/hist','density_oct/'+name,w,code)
    check('density_oct/correct','density_oct/action3',w,'1','3')
    check('density_oct/return7','density_oct/back7',w,'3')
def full(w):
    audit('density_oct_check/lift',w)
    audit('density_oct_check/edgecheck',w,'--hash')
    for code in ('norm','reverse'):
        audit('density_oct_force_check/'+code,w,'rhs8','r8_1','r8_2','r8_3')
    audit('density_oct_force_check/steps',w,'3')
    for code in ('density_eight_low/project8','density_eight_six/transfer'):
        audit(code,w/'candidate8_3',data('density_oct/action3')['sha256'])
    audit('density_eight_six/backcheck',w)
    for code in ('peaks','nine','reverse','small','bound'):
        audit('density_rise_check/'+code,w)
    audit('density_rise_check/candidate',w,'3')
if __name__=='__main__':
    manifest(s8)
    audit('density_oct_check/independent')
    audit('density_rise_check/lift')
    audit('density_rise_check/small')
    assert data('density_oct/force')['sha256']==data('density_oct/checked')['sha256']
    for i,item in enumerate(data('density_oct/action3')['steps'],1):
        assert item['last']==data(f'density_oct_force_check/r8_{i}')['price']
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-8all-')as tmp:
            audit('density_pair7/verify','--keep',tmp)
            build(Path(tmp))
            full(Path(tmp))
    elif '--build'in sys.argv:
        work=Path(sys.argv[sys.argv.index('--build')+1])
        build(work)
        full(work)
    elif '--audit'in sys.argv:full(Path(sys.argv[sys.argv.index('--audit')+1]))
    print('The higher source and the omitted time-separated histories still need bounds.')
