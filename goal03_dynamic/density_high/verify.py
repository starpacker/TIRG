"""Recompute the joint propagation ledger. Use --full to rebuild the large band."""
from pathlib import Path
import json,sys,tempfile
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'free_mean'))
from replay import *
assert __debug__
def large(w):
    from assemble import assemble
    ref=data('density_high/checked')
    meta=assemble(w,144,log=True)
    assert json.loads(json.dumps(meta))==ref['source']
    audit('density_band/product',str(w))
    assert json.loads((w/'result.json').read_bytes())==ref['gram']
    direct=json.loads(execute('density_high/independent',str(w)))
    assert direct['row_max']<2**58
    from residual import fp,np
    n=meta['n']
    m=np.memmap(w/'mat',dtype='<i8',shape=(n,n),mode='r')
    out={}
    assert fp.factor(m,shift=12,report=out)
    assert out['lower_numerator']*2**13>out['denominator']
    del m
    print('Direct and blocked residuals passed.',direct,out,flush=True)
if __name__=='__main__':
    manifest(here)
    check('density_high/summary')
    audit('density_multiply/price')
    audit('density_propagate/verify',*(['--full'] if '--full' in sys.argv else []))
    sys.path.insert(0,str(here.parent/'density_audit'))
    from integer import census
    assert census(144)==data('density_high/census')
    if '--full' in sys.argv:
        parallel([('density_static/reverse','density_static/cubic'),('density_static/forward',),('density_three/verify','density_three/checked')])
        with tempfile.TemporaryDirectory(prefix='tirg-144-') as tmp:large(Path(tmp))
    print('Stationary components only. A sign and Gate D are still open.')
