"""Recompute joint endpoint prices with optional regeneration from frozen data."""
from pathlib import Path
import sys,tempfile
home0=Path(__file__).resolve().parent
sys.path.insert(0,str(home0.parent/'free_mean'))
from replay import *
def band(space):
    audit('density_adjoint4/witness')
    audit('density_adjoint4/certificate',space)
    audit('density_adjoint4/bound',space)
    for name in ('project','solve','audit'):audit('density_extra_freq/'+name,space)
    check('density_spectrum/weight','density_spectrum/checked',space)
    check('density_union/inverse','density_union/inverse',space)
    for name in ('boost','check'):audit('density_adjoint_boost/'+name,space)
def paths(w,space,diag,build):
    if build:
        audit('density_spectrum/scan',w,'18','3')
        check('density_spectrum/intersect','density_spectrum/intersect',w,space)
    for j in range(3,8):
        fn=f'spec18_{j}'
        assert (w/(fn+'.json')).read_bytes()==(d/'density_spectrum'/(fn+'.json')).read_bytes()
    check('density_spectrum/audit_inward','density_spectrum/audit',w)
    check('density_spectrum/columns','density_spectrum/columns',w,space)
    check('density_spectrum/match','density_spectrum/match',w,diag)
    check('density_union/join','density_union/join',diag,space)
    band(space)
if __name__=='__main__':
    if '--work'in sys.argv:
        a=sys.argv.index('--work')
        paths(*map(Path,sys.argv[a+1:a+4]),build='--build'in sys.argv)
    if '--band'in sys.argv:band(Path(sys.argv[sys.argv.index('--band')+1]))
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-joint-')as tmp:
            w,ov,space,diag=(Path(tmp)/a for a in ('w','ov','space','diag'))
            for p in (w,ov,space,diag):p.mkdir()
            audit('density_pair7/verify','--keep',w)
            audit('density_oct/verify','--build',w)
            audit('density_budget/verify','--from-octet',w)
            audit('density_signed/verify','--from-cycle',w)
            sys.path.insert(0,str(d/'density_reprice'))
            from verify import large
            large(ov,space,diag)
            paths(w,space,diag,True)
    manifest(home0)
    check('density_union/form')
    check('density_union/ledger')
    check('density_signed/ledger')
    assert F(data('density_union/ledger')['base']['partial']['359'])>0
    print('All equal-time and >=5 ordinary uniform slots covered. Remaining histories have no sign certificate.')
