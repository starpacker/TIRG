"""Replay in the source checkout. Use --full for the complete R=133 construction."""
import sys,tempfile,json
from pathlib import Path
where=Path(__file__).resolve().parent
sys.path.insert(0,str(where.parent/'free_mean'))
from replay import manifest,check,audit,data,execute
assert __debug__
def fresh(w,integer=False):
    from assemble import assemble
    meta=assemble(w,log=True)
    ref=data('density_band/checked')
    assert json.loads(json.dumps(meta))==ref['source']
    # Native modules are loaded only in subprocesses, allowing temporary cleanup on Windows.
    audit('density_band/product',str(w))
    assert json.loads((w/'result.json').read_bytes())==ref['gram']
    x=json.loads(execute('density_band/residual',str(w)))
    assert x['matrix_sha256']==ref['gram']['matrix_sha256'] and x['row_max']<2**58
    from residual import fp,np
    n=meta['n']
    m=np.memmap(w/'mat',dtype='<i8',shape=(n,n),mode='r')
    y={}
    assert fp.factor(m,shift=12,report=y,integer=integer)
    assert y['lower_numerator']*2**13>y['denominator']
    del m
    print('Full matrix passed both signed residual checks.',x,y,flush=True)
if __name__=='__main__':
    manifest(where)
    check('density_band/limits')
    check('density_band/stencil','density_band/audit')
    audit('density_audit/integer')
    check('density_gauge/check','density_gauge/checked')
    check('density_gauge/audit')
    audit('density_sos/audit')
    if '--full' in sys.argv:
        with tempfile.TemporaryDirectory(prefix='band-verify-') as tmp:fresh(Path(tmp),'--integer' in sys.argv)
        audit('density_select/verify')
    print('Selected static terms and J6 only. No full A sign or Gate D claim.')
