"""Replay all signed contractions and independent checks."""
import sys,tempfile
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'free_mean'))
from replay import *
def generate(w):
    check('density_signed/selection7','density_signed/selection7',w)
    check('density_signed/select8','density_signed/selection',w)
def deep(w):
    for name in ('energy','sharp','held3'):audit('density_signed_check/'+name,w)
    check('density_signed/pilot','density_signed/pilot4',w,'4')
    audit('density_signed/stream',w,'18','3')
    audit('density_signed_check/audit','--level','18','--dir',w)
if __name__=='__main__':
    manifest(base)
    check('density_signed/ledger')
    audit('density_signed_check/audit','--level','18')
    audit('density_signed_check/audit')
    with tempfile.TemporaryDirectory(prefix='tirg-fold-')as tmp:
        check('density_signed/pilot','density_signed/tiny',tmp,'-1')
        if '--full'in sys.argv:
            audit('density_pair7/verify','--keep',tmp)
            audit('density_oct/verify','--build',tmp)
            audit('density_budget/verify','--from-octet',tmp)
            generate(tmp)
            deep(tmp)
    if '--from-cycle'in sys.argv:
        w=Path(sys.argv[sys.argv.index('--from-cycle')+1])
        generate(w)
        deep(w)
    if '--exact'in sys.argv or '--full'in sys.argv:
        check('density_signed/identity','density_signed/exact')
        audit('density_signed_check/direct')
    print('Signed rank 9 and 10 costs verified. No usable stationary sign yet.')
