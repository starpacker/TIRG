"""Latest-center static Newton update using the two frozen independent original slope grids.
For a precise near-boundary validation, target the center instead of plateauing at edge.
No arrow, no gate change."""
from field_strang_validation import *
def run(R,tag,newtag,seed,n=24):
 p=json.loads((here/f'R{R}_pooled_selection.json').read_text());d=json.loads((here/f'R{R}_{tag}.json').read_text());z=d['rows'][1]
 P=np.array([d['r'],d['H']]);f=np.array([z['mean_norm'],z['xi_over_L']-TARGET]);J=np.mean([np.array(x['J'])for x in p['rows']],axis=0);k=R/3
 delta=-np.linalg.solve(J,f);new=P+np.clip(delta,[-.6,-.5*k**2.5],[.6,.5*k**2.5])
 out=dict(scope='static-only latest-center Newton with frozen original slope grids and original trust radius, independent new validation',R=R,validation_tag=tag,center=P.tolist(),static_error=f.tolist(),jacobian=J.tolist(),unclipped_delta=delta.tolist(),new=new.tolist(),physical_new=(new/np.array([k*k,k**2.5])).tolist(),seed=seed,n=n)
 (here/f'R{R}_{tag}_local_update.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
 paired(R,float(new[0]),float(new[1]),seed,n=n,h=.004,burn=8.,sample=20.,tag=newtag)
if __name__=='__main__':
 import sys
 run(int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]))
