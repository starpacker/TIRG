"""Re-evaluate the bounds from signed coefficients. No random draws or fit."""
from pathlib import Path
import sys,os,subprocess,json
from hashlib import sha256
here=Path(__file__).resolve().parent
d=here.parent
def check(code,name=None,*args):
    got=subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(code+'.py')),*args],
                                cwd=d.parent,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
    ref=json.loads((d/((name or code)+'.json')).read_bytes())
    assert json.loads(got)==ref,code
    print(name or code,'OK',flush=True)
    return ref
if __name__=='__main__':
    assert __debug__
    for row in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,k=row.split('  ',1)
        assert sha256((d.parent/k).read_bytes()).hexdigest()==h,k
    if '--full' in sys.argv:
        subprocess.run([sys.executable,'-B','-X','utf8',str(d/'damped/verify.py'),'--full'],check=True)
        for kind in ('source','force'):
            check('strong_angular/sample_costs','strong_angular/'+kind,kind)
        check('jac_cost/check','jac_cost/checked')
        check('shifted_audit/row')
    check('strong_angular/verify')
    unsplit=check('shifted/cert','shifted/checked')
    split=check('shifted/cert','shifted/split_checked','--split')
    assert set(unsplit)==set(split)=={f'{k}_{p}' for k in (9,18,45) for p in range(1,5)}
    assert all(v['adjustment']=='0' for r in (unsplit,split) for v in r.values())
    check('shifted_audit/recheck')
    check('shifted_audit/recheck','shifted_audit/split_recheck','--split')
    if '--full' in sys.argv:check('shifted/apply','shifted/units')
    check('shifted/combine')
    t=check('shifted/table')
    print('Full six-zero bound',t['six_zero_sector_only'],'No reopening. Gate D NOT PASSED.')
