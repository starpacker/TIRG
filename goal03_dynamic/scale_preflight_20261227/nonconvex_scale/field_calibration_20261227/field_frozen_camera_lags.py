"""Existing static shell arrays only: frozen 5-frame symmetric covariance audit."""
import argparse,json
from pathlib import Path
import numpy as np

def metrics(x,noise):
    y=x-x.mean(axis=(0,1))
    S=float(np.mean(abs(y)**2))
    r=np.array([np.mean((y[j:]*y[:-j].conj()).real)/S for j in range(1,5)])
    obs=r*S/(S+noise)
    return np.r_[S,r,obs]
def run(path):
    path=Path(path); meta=json.loads(path.with_suffix('.json').read_text()); data=np.load(path)
    out={'scope':'existing independent chains; symmetric lag diagnostics, not arrow or continuum certificate',
         'R':meta['R'],'seed':meta['seed'],'n':meta['n'],'frame':.004,'rows':[]}
    for k in [9,18,45]:
        x=data[f'shell{k}']; noise=meta['noise'][str(k)]; n=x.shape[1]
        v=metrics(x,noise); jk=np.array([metrics(np.delete(x,j,axis=1),noise) for j in range(n)])
        se=np.sqrt((n-1)/n*np.sum((jk-jk.mean(0))**2,axis=0))
        assert n==meta['n'] and np.allclose(v[0],next(q['S'] for q in meta['rows'] if q['shell']==k))
        c=np.r_[1.,v[5:]]; mat=c[abs(np.arange(5)[:,None]-np.arange(5)[None,:])]
        assert np.linalg.eigvalsh(mat)[0]>0
        out['rows'].append(dict(shell=k,S=v[0],signal_acf=v[1:5].tolist(),observed_acf=v[5:].tolist(),
             observed_matrix=mat.tolist(),chain_jackknife_SE=se.tolist()))
    target=path.with_name(path.stem+'_lags.json')
    target.write_text(json.dumps(out,indent=2)+'\n')
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('path');a=p.parse_args();print(json.dumps(run(a.path),indent=2))
