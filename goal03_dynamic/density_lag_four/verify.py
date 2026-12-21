"""Quick replay. --algebra compares overlap sums with explicit emission.
--full assumes all density_all_pre/cache_end.py products are available.
"""
import os,subprocess,sys,json,tempfile
from pathlib import Path
import numpy as np
src=Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(src/(name+'.py')),*args],check=True)
def compare_metadata(complete):
    from tighter import aggregate,scalar,cost,charge,key,f
    old=json.loads((src/'dynamic.json').read_bytes())
    assert len(old['rows'])==80
    check={}
    for t,m in old['rows'].items():
        E=np.array(m['kernel'])
        if len(t)==1:
            q=charge(E,f.root['acd'.index(t)])
        else:
            i=t.replace('-','/')
            q=scalar(key(i),E)
            q[0]=min(q[0],cost(i,m['raw'],E))
        check[t]=q
        np.testing.assert_allclose(m['charge'],q,rtol=5e-8,atol=1e-11)
    np.testing.assert_allclose(aggregate(check,lambda _:True)['fees'],old['complete']['fees'],rtol=3e-8)
    if complete:
        from charge4 import digest4
        d=digest4()
        for k,v in d['rows'].items():
            np.testing.assert_allclose(v['kernel'],old['rows'][k]['kernel'],rtol=5e-7,atol=1e-12)
            np.testing.assert_allclose(v['charge'],old['rows'][k]['charge'],rtol=5e-7,atol=1e-9)
if __name__=='__main__':
    full='--full'in sys.argv
    if full:
        for t in ('flow','scale','static4','charge4'):run(t)
    compare_metadata(full)
    run('tighter')
    if full or '--algebra'in sys.argv:run('sixgram')
    print('OK')
