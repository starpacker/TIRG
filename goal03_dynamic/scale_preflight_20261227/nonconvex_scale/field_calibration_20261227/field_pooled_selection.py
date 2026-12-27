"""Combine independent static calibration centers with shared-noise local slopes.
Arms within each round NOT treated as independent measurements. No time-arrow data."""
from field_static_preflight import *
def pooled(R,tags=('initial','round2')):
    G=np.zeros((2,2));b=np.zeros(2);rows=[]
    for tag in tags:
        d=json.loads((here/f'R{R}_{tag}.json').read_text());p=np.array(d['params']);f=np.array([[x['mean_norm'],x['xi_over_L']-TARGET]for x in d['rows']])
        J=np.column_stack(((f[2]-f[1])/(p[2,0]-p[1,0]),(f[4]-f[3])/(p[4,1]-p[3,1])))
        se=np.maximum(np.array(d['rows'][0]['jackknife_SE'])[[1,2]],[.04,.015]);V=np.diag(1/se**2);G+=J.T@V@J;b+=J.T@V@(J@p[0]-f[0])
        rows.append(dict(tag=tag,center=p[0].tolist(),static_error=f[0].tolist(),J=J.tolist(),center_SE=se.tolist(),local_root=(p[0]-np.linalg.lstsq(J,f[0],rcond=1e-7)[0]).tolist(),sampled_lo=p.min(0).tolist(),sampled_hi=p.max(0).tolist()))
    p=np.linalg.solve(G,b);lo=np.min([x['sampled_lo']for x in rows],axis=0);hi=np.max([x['sampled_hi']for x in rows],axis=0);q=np.clip(p,lo,hi);kap=R/3
    out=dict(scope='development static-only pooled local linear calibration (independent rounds, conditional slopes; heuristic covariance not confirmatory)',R=R,rows=rows,unclipped=p.tolist(),candidate=q.tolist(),physical_candidate=(q/np.array([kap**2,kap**2.5])).tolist(),heuristic_parameter_SE=np.sqrt(np.diag(np.linalg.inv(G))).tolist(),clipped=bool(np.any(q!=p)))
    (here/f'R{R}_pooled_selection.json').write_text(json.dumps(out,indent=2)+'\n');print(R,out['candidate'],out['physical_candidate'],out['heuristic_parameter_SE'],out['clipped'],flush=True);return q
if __name__=='__main__':
    for R in [3,4,5]:
        if (here/f'R{R}_round2.json').exists():pooled(R)
