"""Static-only weighted update using all development centers incl failed validation(s)."""
from field_strang_validation import *
def update(R,tags):
 p=json.loads((here/f'R{R}_pooled_selection.json').read_text());G=np.zeros((2,2));b=np.zeros(2)
 for row in p['rows']:
    J=np.array(row['J']);V=np.diag(1/np.array(row['center_SE'])**2);G+=J.T@V@J;b+=J.T@V@(J@np.array(row['center'])-np.array(row['static_error']))
 J=np.mean([np.array(r['J'])for r in p['rows']],axis=0);rows=[]
 for tag in tags:
    d=json.loads((here/f'R{R}_{tag}.json').read_text());z=d['rows'][1];P=np.array([d['r'],d['H']]);f=np.array([z['mean_norm'],z['xi_over_L']-TARGET]);se=np.maximum(np.array(z['jackknife_SE'])[[1,2]],[.04,.015]);V=np.diag(1/se**2);G+=J.T@V@J;b+=J.T@V@(J@P-f);rows.append(dict(tag=tag,center=P.tolist(),static_error=f.tolist(),SE=se.tolist()))
 kap=R/3;candidate=np.linalg.solve(G,b);radius=np.array([.6,.5*kap**2.5]);new=P+np.clip(candidate-P,-radius,radius)
 out=dict(scope='static-only pooled center update, failed/marginal validations become development, new independent root',R=R,rows=rows,unclipped=candidate.tolist(),new=new.tolist(),physical_new=(new/np.array([kap**2,kap**2.5])).tolist(),heuristic_SE=np.sqrt(np.diag(np.linalg.inv(G))).tolist())
 (here/f'R{R}_{tags[-1]}_update.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True);return new
if __name__=='__main__':
 import sys
 R=int(sys.argv[1]);tags=sys.argv[2:];P=update(R,tags);paired(R,float(P[0]),float(P[1]),202612270750+R,n=24,h=.004,burn=8.,sample=20.,tag='validate3')
