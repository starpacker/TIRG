"""Post-paired-development heuristic only: Gaussian covariance metric sensitivity.
Does NOT estimate or bound actual score; ignores nonlinear divergence/control.
Train only on bases of roots964/965, evaluate directional magnitudes on966/967.
"""
import numpy as np,json
from pathlib import Path
from R3_matched_weak_witness_development import SEL,NOISE
def real(a):return np.concatenate([a.real.reshape(*a.shape[:-2],-1),a.imag.reshape(*a.shape[:-2],-1)],axis=-1)
def get(root,seed,name):
    p=Path(root)/str(seed)/'receipt.npz'
    with np.load(p,allow_pickle=False)as z:X=z['X'];F=z['F'];s=z['starts']
    ix=SEL[name];f=s[:,None]+np.arange(5)[None,:]
    x=real(X[1,f].transpose(0,2,1,3)[...,ix]);v=[]
    for a in [0,1]:
        for b in [0,1]:v.append(real(F[1,a,b,f].transpose(0,2,1,3)[...,ix]))
    return x,v
def metrics(vm,wm,vp,wp,I):
    q=lambda v,w:np.einsum('...i,ij,...j->...',v,I,w)
    dv=vm-vp;sv=vm+vp;dw=wm-wp
    a=q(dv,dv);b=q(dw,dw)+.25*(a*q(sv,sv)+q(dv,sv)**2)
    return np.array([a.mean(),b.mean()])
def main(root):
    rows=[]
    for name in ['A','B']:
        P=[get(root,s,name)[0]for s in [202612270964,202612270965]]
        p=np.concatenate(P).reshape(-1,30);cov=np.cov(p,rowvar=False)
        n=np.tile(NOISE[SEL[name]]/2,5);S=np.diag(np.r_[n,n]);Q=cov+S
        v=[get(root,s,name)[1]for s in [202612270966,202612270967]];vm,wm,vp,wp=[np.concatenate([a[i]for a in v])for i in range(4)]
        raw=metrics(vm,wm,vp,wp,np.linalg.inv(S));hyp=metrics(vm,wm,vp,wp,np.linalg.inv(Q))
        rows.append(dict(camera=name,train_covariance_eigenvalues=np.linalg.eigvalsh(Q).tolist(),validation_raw_directional_moment=raw.tolist(),hypothetical_Gaussian_metric_moment=hyp.tolist(),raw_over_hypothetical=(raw/hyp).tolist()))
    out=dict(scope='posthoc developmental covariance distance only; Gaussian substitution is not an actual weak KL bound, nonlinear divergence and datum dependence unpriced',rows=rows)
    Path('R3_transport_metric_screen.json').write_text(json.dumps(out,indent=2)+'\n');print({r['camera']:{k:v for k,v in r.items()if k!='train_covariance_eigenvalues'}for r in rows})
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);a=p.parse_args();main(a.root)
