"""Cross-check precompiled A=3 tables, or rebuild fresh occupation moments."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from occ import *
from stop import optimize
def check():
    occ=read(site/'occ.json')
    old=read(site/'stop.json')
    prices=read(site/'endpoint.json')
    assert len(occ['shape'])==45
    a=aggregate(occ['detailed'],lambda _:True)
    np.testing.assert_allclose(a['matrix'],occ['all']['matrix'],rtol=1.e-10)
    h=optimize(old['choices'])['paid']
    np.testing.assert_allclose(h['matrix'],old['paid']['matrix'],rtol=2.e-8)
    oldsum=sum(np.asarray(v['matrix'])for v in prices['parts'].values())
    oldsum[:,3]/=3.
    np.testing.assert_allclose(oldsum,prices['all']['matrix'],rtol=2.e-8)
    for t in read(site/'audit.json').values():
        assert t['time']<1.e-10 and max(t[j]for j in ('occ','halved','empty'))<3.e-11
    L=np.array(read(stage/'response.json')['all']['matrix'])
    X=np.array(a['matrix']);X[:,:3]+=L[:,:3]
    return fees(X)
if __name__=='__main__':
    v=check()
    print(v,flush=True)
    target=site/'joint.json'
    if '--store'in sys.argv:
        with target.open('x')as g:json.dump(v,g,indent=1);g.write('\n')
    else:np.testing.assert_allclose(v['matrix'],read(target)['matrix'],rtol=2.e-8)
    if '--full'in sys.argv or '--algebra'in sys.argv:
        def job(file):subprocess.run([sys.executable,'-B','-X','utf8',str(file)],check=True)
        with tempfile.TemporaryDirectory(prefix='tirg-h3-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            if '--full'in sys.argv:
                job(local/'single.py')
                job(site/'counted.py')
                job(site/'end3.py')
                job(site/'stop.py')
                job(site/'audit.py')
            job(site/'occ.py')
    print('OK')
