"""Frozen development-only odd closure/neutral feature projection.
No finite drive and no use of original or R6 confirmation sets. Train on roots
964/965, validate on complementary roots966/967, never tune to validation.
"""
import numpy as np,json,itertools
from pathlib import Path
from scipy.stats import t
from camera_bounded_closure_witness import SIGMA
from R3_matched_weak_witness_development import SEL
def canonical(items):
    # Sort factors to remove equivalent commuting-products. Each factor mode,time,conjugate.
    return tuple(sorted(items))
def reverse(a):return canonical((i,4-s,k)for i,s,k in a)
def basis(name):
    out=set()
    if name=='A':
        for a,b,c,d in itertools.product(range(5),repeat=4):
            if b>c:continue
            out.add(canonical([(0,a,0),(1,b,0),(1,c,0),(2,d,0)]))
        # Simple neutral amplitude cross products, all ordered temporal patterns.
        for i,j in itertools.combinations(range(3),2):
            for a,b in itertools.product(range(5),repeat=2):
                out.add(canonical([(i,a,0),(i,a,1),(j,b,0),(j,b,1)]))
    elif name=='B':
        for a,b,c in itertools.product(range(5),repeat=3):
            out.add(canonical([(0,a,1),(1,b,0),(2,c,0)]))
    else:raise ValueError(name)
    return tuple(sorted(a for a in out if a<reverse(a)))
def psi(X,V,W):
    a=X/SIGMA;b=V/SIGMA;c=W/SIGMA
    q=1+abs(a)**2;d=2*(a.conj()*b).real/q;e=(abs(b)**2+2*(a.conj()*c).real)/q
    return np.stack([a,b-.5*a*d,c-.5*b*d+a*(-.5*e+.375*d*d)])/np.sqrt(q)
def product(p,a):
    out=np.zeros((3,*p.shape[1:-2]),complex);out[0]=1
    for i,s,k in a:
        z=p[...,s,i];z=z.conj()if k else z
        q=out.copy()
        for j in range(3):out[j]=sum(q[l]*z[j-l]for l in range(j+1))
    return out.real
def feature(X,V,W,name):
    p=psi(X,V,W);B=basis(name);return np.stack([(product(p,a)-product(p,reverse(a)))/2 for a in B],axis=-1)
def receipt(path):
    # Each array [level,film,chain,feature]. All data were frozen in paired screen.
    with np.load(path,allow_pickle=False)as z:
        meta=json.loads(str(z['meta']));X=z['X'];F=z['F'];E=z['eta'];S=z['starts'];n=meta['cfg']['n']
    raw={}
    for name in ['A','B']:
        ix=SEL[name];rec=[];j=2 if name=='A' else 1
        frames=S[:,None]+np.arange(5)[None,:]
        for lev in range(2):
            x=X[lev,frames].transpose(0,2,1,3)[...,ix]+E[...,ix]
            q=[]
            for ori in [0,1]:
                v=F[lev,ori,0,frames].transpose(0,2,1,3)[...,ix]
                w=F[lev,ori,1,frames].transpose(0,2,1,3)[...,ix]
                q.append(feature(x,v,w,name))
            rec.append(np.stack([q[0][0],.5*(q[0][j]-q[1][j])],axis=1))
        raw[name]=np.array(rec)
        assert raw[name].shape==(2,len(S),2,n,len(basis(name)))
    return raw,meta
def fit(data):
    # Predeclared fine-level training only; ridge .10 * trace/d.
    f=data[1,:,0].reshape(-1,data.shape[-1]);m=data[1,:,1].mean(axis=(0,1))
    G=(f.T@f)/len(f);ridge=.1*np.trace(G)/len(G)
    assert ridge>0
    w=np.linalg.solve(G+ridge*np.eye(len(G)),m)
    norm=np.sqrt(w@G@w)
    if norm<=1e-20:return np.zeros_like(w),ridge,0.
    w/=norm
    return w,ridge,float(w@m)
def validate(data,w,e):
    f=data[:,:,0]@w;m=data[:,:,1]@w;n=f.shape[2]
    a=np.stack([(f*f).mean(axis=1),m.mean(axis=1)],axis=1)
    p=a.mean(-1);se=a.std(-1,ddof=1)/np.sqrt(n);D=a[1]-a[0];dd=D.mean(-1);ds=D.std(-1,ddof=1)/np.sqrt(n);q=float(t.ppf(.975,n-1));R=q*se[1]+abs(dd)+q*ds
    G=p[1,0];m=p[1,1];gup=G+R[0];ml=max(0,abs(m)-R[1]);lo=.5*max(0,2*ml/np.sqrt(gup)-e)**2 if gup>0 else 0.
    return dict(n=n,level_mean=p.tolist(),level_SE=se.tolist(),paired_delta=dd.tolist(),paired_SE=ds.tolist(),finite_history_point_variational_lower=2*m*m/G if G>0 else 0.,nominal_expanded_plus_history_lower=lo)
def run(root):
    root=Path(root);data={};meta=[]
    for seed in range(202612270964,202612270968):
        result,m=receipt(root/str(seed)/'receipt.npz');data[seed]=result;meta.append(m)
    out=dict(scope='prospectively frozen division of paired development data; no holdout from original or R6; independent root validation, nominal numerical lower only',train_roots=[202612270964,202612270965],validation_roots=[202612270966,202612270967],rows={})
    for name,e in [('A',4.888606529209719e-7),('B',6.754571103597001e-12)]:
        tr=np.concatenate([data[s][name]for s in out['train_roots']],axis=3);vl=np.concatenate([data[s][name]for s in out['validation_roots']],axis=3)
        w,ridge,fit_m=fit(tr);res=validate(vl,w,e);out['rows'][name]=dict(n_features=len(w),basis=basis(name),weights=w.tolist(),ridge=float(ridge),train_m=fit_m,validation=res)
    Path('R3_paired_frozen_feature_projection.json').write_text(json.dumps(out,indent=2)+'\n');print({k:{j:v for j,v in x.items()if j not in ['basis','weights']} for k,x in out['rows'].items()})
def audit():
    rng=np.random.default_rng(202612270981);X=rng.normal(size=(4,5,3))+1j*rng.normal(size=(4,5,3));V=.1*X;W=.03*X
    rows=[]
    for name in ['A','B']:
        z=feature(X,V,W,name);rev=feature(X[:,::-1],V[:,::-1],W[:,::-1],name)
        p=feature(-X,V,-W,name);par=(1 if name=='A' else -1)*np.array([1,-1,1])[:,None,None]
        d=max(np.max(abs(z+rev)),np.max(abs(p-z*par)))
        eps=1e-4;E=np.zeros_like(X);a=feature(X+eps*V+eps*eps*W,E,E,name)[0];b=feature(X-eps*V+eps*eps*W,E,E,name)[0]
        e1=np.max(abs((a-b)/(2*eps)-z[1]));e2=np.max(abs((a+b-2*z[0])/(2*eps*eps)-z[2]));assert d<1e-12 and e1<1e-6 and e2<1e-5
        rows.append(dict(camera=name,n_features=len(basis(name)),parity_time_odd_max=float(d),FD_first=float(e1),FD_second=float(e2)))
    Path('paired_detector_frozen_features_audit.json').write_text(json.dumps(dict(scope='artificial arrays only, no actual paired receipt read',rows=rows),indent=2)+'\n');print(rows)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--root');a=p.parse_args();run(a.root)if a.root else audit()
