"""Regenerate the four-direction L2 screens in a fresh workspace or check the saved endpoints."""
import os,sys,json,subprocess,argparse,tempfile
from pathlib import Path
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
here=Path(__file__).resolve().parent
def run(prog,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(here/(prog+'.py')),*map(str,args)],check=True)
def verify():
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    p.add_argument('--algebra',action='store_true')
    p.add_argument('--work',type=Path,nargs=2,metavar=('ANGLE','RH'))
    opts=p.parse_args()
    for name in ('shape','combine'):run(name)
    from lag_cost import norm,bill
    archive=json.loads((here/'scale.json').read_bytes())
    for label in ('pre','end'):
        doc=json.loads((here/(label+'.json')).read_bytes())
        with np.load(here/(label+'.npz'))as data:
            for key,row in doc.items():
                for m in range(6,10):
                    val=norm(np.linalg.norm(data[key+str(m)],axis=0)[None,:])[0]
                    np.testing.assert_allclose(row['orders'][m],val)
    coarse={k:np.asarray(archive['op'])@np.asarray(v)for k,v in archive['source'].items()}
    np.testing.assert_allclose(bill(coarse)['matrix'],archive['total']['matrix'])
    if opts.full or opts.algebra:run('direction_audit')
    if opts.full or opts.work:
        with tempfile.TemporaryDirectory(prefix='tirg-d4-')as out:
            dest=Path(out)
            if opts.full:
                angle,rh,end=(dest/x for x in ('angle','rh','end'))
                for t in (angle,rh,end):t.mkdir()
                run('record',rh,8)
                run('lag_cost',rh)
                run('fiber',rh)
                run('moments',angle)
                run('early',angle)
                run('endpoint',end,10)
                for label,root in (('pre',rh),('end',end)):
                    run('ramps',root,dest,label)
                    with np.load(here/(label+'.npz'))as src,np.load(dest/(label+'.npz'))as actual:
                        for k in src.files:np.testing.assert_allclose(actual[k],src[k],rtol=5e-6,atol=1e-10)
                run('mixed')
            else:angle,rh=opts.work
            run('audit',angle)
            run('combine',angle,rh,dest)
            for s in ('ac','dc','dac','ddc'):
                doc=json.loads((dest/(s+'.json')).read_bytes())
                ref=json.loads((here/'expanded.json').read_bytes())['terms'][s]
                for k in ('matrix','contacts'):
                    np.testing.assert_allclose(doc[k],ref[k],rtol=2e-6,atol=1e-10)
    print('D4 A=1 m=6..9 float screen checked')
if __name__=='__main__':verify()
