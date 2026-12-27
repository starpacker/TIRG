"""Analytic UV baseline + low-dimensional physical residual comparison, development only.
Do not select an extrapolator or open R6 until all scales independently validated.
"""
from field_static_preflight import *
def baseline(R):
    _,K=modes(R);k=R/3;m=9/(2*np.pi*TARGET)**2
    return np.array([m/k**2-np.sum(1/(K+m))/(2*k),-.02*np.sum(K/(K+m))/k**3])
def run():
    rows=[]
    for R,tag in [(3,'validate2'),(4,'validate1'),(5,'validate1')]:
        d=json.loads((here/f'R{R}_{tag}_update.json').read_text());k=R/3;b=baseline(R);v=np.array(d['physical_new']);s=np.array(d['heuristic_SE'])/np.array([k**2,k**2.5])
        rows.append(dict(R=R,tag=tag,baseline=b.tolist(),candidate=v.tolist(),heuristic_SE=s.tolist(),residual=(v-b).tolist()))
    rs=np.array([r['R']for r in rows]);Y=np.array([r['residual']for r in rows]);S=np.array([r['heuristic_SE']for r in rows]);results=[]
    for j,name in enumerate(['r_phys','H_phys']):
       for p in [0,1]:
          X=np.stack([np.ones(len(rs)),3/rs],axis=1)[:,:p+1];errs=[]
          for i in range(len(rs)):
             keep=np.arange(len(rs))!=i;Z=X[keep]/S[keep,j,None];y=Y[keep,j]/S[keep,j]
             w=np.linalg.lstsq(Z,y,rcond=None)[0];pred=X[i]@w;var=X[i]@np.linalg.inv(Z.T@Z)@X[i]
             errs.append(dict(R=int(rs[i]),prediction_residual=float(pred),observed_residual=float(Y[i,j]),normalized_diff=float((pred-Y[i,j])/np.sqrt(S[i,j]**2+var))))
          results.append(dict(quantity=name,residual_basis=['constant','1/kappa'][:p+1],leave_one_scale_out=errs,rms_normalized=float(np.sqrt(np.mean([x['normalized_diff']**2 for x in errs])))))
    out=dict(scope='unvalidated development candidate comparison, no R6 evaluation/no extrapolator selection/no arrow data',target=TARGET,rows=rows,results=results)
    (here/'field_hartree_counterterm_preflight.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
