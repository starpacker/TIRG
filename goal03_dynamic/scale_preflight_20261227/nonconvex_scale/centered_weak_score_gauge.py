"""Actual passive Gibbs weak-score hidden constant translation gauge.
The physical source remains zero; same fixed nonzero-mode cameras; static diagnostic."""
from physical_weak_score_galerkin import *
from scipy.linalg import lstsq
r=json.loads((here/'physical_weak_score_galerkin_v2.json').read_text());c1=np.array(r['h_coeff']);c2=np.array(r['ell_coeff'])
def dot(a,b):return np.sum((a.conj()*b).real,axis=-1)
def all_features(X,need_deriv=False):
    b,B,odd,even=features(X)
    h,dh,Lh=apply(odd,c1);ell,de,Le=apply(even,c2)
    F=M.field(X);DB=-.5*M.modes(F**2);DB[:,i0]-=1
    LB=-N*X[:,i0].real+dot(DB,B)
    a=b-dh;d=dot(b,B);r1=d-Lh
    result=(b,B[:,i0].real,DB,LB,h,dh,Lh,ell,de,Le,a,d,r1,even)
    if need_deriv:
        # exact degree<=7 central derivative of scalar Lh and gradient of h:
        t=.125
        nodes=np.array([-4,-3,-2,-1,1,2,3,4])
        weights=np.linalg.solve(np.array([nodes.astype(float)**p for p in range(8)]),np.array([0,1,0,0,0,0,0,0.]))
        H=np.zeros(len(X));G=np.zeros_like(X);D=np.zeros(len(X));R=np.zeros(len(X))
        for node,w in zip(nodes,weights):
            T=X.copy();T[:,i0]+=t*node;b1,B1,odd1,_=features(T);h1,g1,l1=apply(odd1,c1)
            H+=w*h1/t;G+=w*g1/t;D+=w*l1/t;R+=w*(dot(b1,B1)-l1)/t
        Ld=D-dot(DB,dh)
        return (*result,H,G,Ld,R)
    return result
def make2(rng,n,deriv=False):
    X,p=sample(rng,n);rows=[all_features(v,deriv)for v in np.array_split(X,(n+31)//32)]
    out=[]
    for idx in range(len(rows[0])):
        if idx==13:out.append(tuple(np.concatenate([r[idx][j]for r in rows])for j in range(3)))
        else:out.append(np.concatenate([r[idx]for r in rows]))
    return out,p
def run():
    rng=np.random.default_rng(202612270611);t=time.time()
    q,p=make2(rng,1024,False)
    b,B0,DB,LB,h,dh,Lh,ell,de,Le,a,d,r1,even=q
    c=-np.mean(h*B0)/np.mean(B0**2)
    # three predeclared gauges: unchanged, old finite shift coefficient, least square passive trained.
    cs=[0.,.824/.02,c]
    coeff=[]
    for c in cs:
        hc=h+c*B0;dc=dh+c*DB;s=dot(a,dc);x,rank=fit(even[2],s);coeff.append(x)
    # independent held, derivative audit on 256 of held only (saving recomputation)
    q,qprop=make2(rng,1024,False)
    b,B0,DB,LB,h,dh,Lh,ell,de,Le,a,d,r1,even=q
    rows=[]
    for c,x in zip(cs,coeff):
        hc=h+c*B0;dc=dh+c*DB;bc=b+c*DB;dc_source=d+c*LB;s=dot(a,dc);ec,ge,Le_c=apply(even,x);j=hc[:,None]*a-ge
        rows.append(dict(c=float(c),h=stats(hc),grad_h=stats(np.linalg.norm(dc,axis=1)),drift=stats(np.linalg.norm(bc,axis=1)),r1=stats(dc_source-(Lh+c*LB)),r2_trial=stats(s-Le_c),second_current_trial=stats(np.linalg.norm(j,axis=1)),ell_grad=stats(np.linalg.norm(ge,axis=1)),ell_coeff=x.tolist()))
    v,auditp=make2(rng,64,True)
    b,B0,DB,LB,h,dh,Lh,ell,de,Le,a,d,r1,even,H,G,Ld,R=v
    errors=[]
    for c in cs:
        actual=dot(a,dh+c*DB)-(Le+c*Ld)
        predicted=dot(a,dh)-Le+c*R
        errors.append(float(np.max(abs(actual-predicted))))
    out=dict(scope='unchanged physical R3 passive Gibbs held centered weak-score coordinate gauge; no active evaluation, no camera coefficient/error certificate',seed=202612270611,n_train=1024,n_held=1024,audit_n=64,proposals=[p,qprop,auditp],rows=rows,transform_residual_identity_error=errors,elapsed=time.time()-t)
    (here/'centered_weak_score_gauge.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({**out,'rows':[{k:v for k,v in row.items()if k!='ell_coeff'}for row in rows]},indent=2))
if __name__=='__main__':run()
