"""Read-only receipt check. --full rebuilds intermediates in a fresh scratch directory."""
from pathlib import Path
import os,sys,subprocess,tempfile,json
import numpy as np
assert __debug__
here=Path(__file__).resolve().parent
def read(k):return json.loads((here/(k+'.json')).read_bytes())
def quick():
    groups=read('profile')['groups']
    trial=read('trial')
    assert sum(sum(g['words'])for g in groups.values())==6409602
    assert sum(g['links']for g in groups.values())==41976637
    for tag,g in trial['groups'].items():
        np.testing.assert_allclose(np.sum(g['trial'],axis=0)[0],groups[tag]['gaussian_projection'],atol=3e-9,rtol=1e-10)
    z=sum(np.sum(g['trial'],axis=0)for g in trial['groups'].values())
    np.testing.assert_allclose(z,trial['degrees'],atol=2e-10)
    np.testing.assert_allclose(z.sum(),trial['total'],atol=2e-10)
    s=read('profile')['linear']
    for k,t in [('separate_abs','separate'),('pair_abs','paired')]:
        np.testing.assert_allclose(s[k],np.sum([v[t]for v in s['per_pair']],axis=0))
def run(k,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(here/(k+'.py')),*args],check=True)
if __name__=='__main__':
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    quick()
    run('low','--fast')
    run('five','--fast')
    if '--algebra'in sys.argv or '--full'in sys.argv:
        run('check')
        run('test_close')
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-d3-verify-')as root:
            os.environ['TIRG_PRE_D3']=root
            for step in ('profile','cache_end','lag','low','five','six'):run(step)
    print('OK')
