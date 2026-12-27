"""Retain failed independent development revision; static-only update and new validation."""
from field_strang_validation import *
def update(R,tag='validate1'):
    p=json.loads((here/f'R{R}_pooled_selection.json').read_text());d=json.loads((here/f'R{R}_{tag}.json').read_text());z=d['rows'][1]
    G=np.zeros((2,2));b=np.zeros(2)
    for row in p['rows']:
       J=np.array(row['J']);V=np.diag(1/np.array(row['center_SE'])**2);G+=J.T@V@J;b+=J.T@V@(J@np.array(row['center'])-np.array(row['static_error']))
    # center slope averaged from two independent development grids; validation contributes only static center.
    J=np.mean([np.array(r['J'])for r in p['rows']],axis=0);se=np.maximum(np.array(z['jackknife_SE'])[[1,2]],[.04,.015]);V=np.diag(1/se**2);P=np.array(p['candidate']);f=np.array([z['mean_norm'],z['xi_over_L']-TARGET]);G+=J.T@V@J;b+=J.T@V@(J@P-f)
    candidate=np.linalg.solve(G,b);kap=R/3;radius=np.array([.6,.5*kap**2.5]);new=P+np.clip(candidate-P,-radius,radius)
    out=dict(scope='static-only development update after failed/marginal validation, new independent root required',R=R,validation_tag=tag,old=P.tolist(),validation_static_error=f.tolist(),validation_SE=se.tolist(),unclipped=candidate.tolist(),new=new.tolist(),physical_new=(new/np.array([kap**2,kap**2.5])).tolist(),heuristic_SE=np.sqrt(np.diag(np.linalg.inv(G))).tolist())
    (here/f'R{R}_{tag}_update.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True);return new
if __name__=='__main__':
    import sys
    R=int(sys.argv[1]);P=update(R);paired(R,float(P[0]),float(P[1]),202612270740+R,n=16,h=.004,burn=6.,sample=16.,tag='validate2')
