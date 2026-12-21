"""Check ten-point screening arithmetics. --full reconstructs the signed dynamic maps."""
from pathlib import Path
import tempfile,subprocess,sys,json,os
import numpy as np
folder=Path(__file__).resolve().parent
def run(name,*args):
    cmd=[sys.executable,'-B','-X','utf8',str(folder/(name+'.py'))]+list(map(str,args))
    subprocess.run(cmd,check=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
def check():
    run('base')
    import base
    for n in (2,3):
        d=json.loads((folder/f'order{n}.json').read_bytes())
        assert len(d['prices'])==84 and len(d['counts'])==14
        for t in d['prices'].values(): assert min(t)>=0
        base.save('order'+str(n),dict(prices=d['prices'],counts=d['counts'],
             summary=base.account(np.asarray(base.j.account(d['prices'])['units']))))
    new=json.loads((folder/'move.json').read_bytes())
    for k,z in d['prices'].items():z[0]=min(z[0],new['transport'][k])
    base.save('move',dict(transport=new['transport'],result=base.account(np.asarray(base.j.account(d['prices'])['units']))))
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-ten-')as workspace:
            run('prepare',workspace)
            run('direct',workspace,2)
            run('direct',workspace,3)
            run('move',workspace)
    print('Floating diagnostic checks passed.')
if __name__=='__main__':check()
