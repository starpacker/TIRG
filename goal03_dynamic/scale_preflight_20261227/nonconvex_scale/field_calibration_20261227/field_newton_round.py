"""Static-only local Newton/trust-region development step, independent seed per round."""
from field_static_preflight import *
def candidate(R,tag='initial'):
    d=json.loads((here/f'R{R}_{tag}.json').read_text());p=np.array(d['params']);f=np.array([[x['mean_norm'],x['xi_over_L']-TARGET]for x in d['rows']])
    J=np.column_stack(((f[2]-f[1])/(p[2,0]-p[1,0]),(f[4]-f[3])/(p[4,1]-p[3,1])))
    # fixed static-only target; clip to sampled one-step rectangle.
    dx=np.linalg.lstsq(J,-f[0],rcond=1e-7)[0];radius=np.array([abs(p[2,0]-p[0,0]),abs(p[4,1]-p[0,1])]);dr=np.clip(dx,-radius,radius);new=p[0]+dr
    kap=R/3;out=dict(R=R,based_on=tag,center=p[0].tolist(),error=f[0].tolist(),J=J.tolist(),condition=float(np.linalg.cond(J)),unclipped=dx.tolist(),radius=radius.tolist(),accepted_step=dr.tolist(),new=new.tolist(),physical_new=(new/np.array([kap**2,kap**2.5])).tolist(),criterion='static mean normalized and xi/L only; no arrow')
    return new,out
def run2(R,seed):
    p,doc=candidate(R);(here/f'R{R}_round2_selection.json').write_text(json.dumps(doc,indent=2)+'\n')
    dr=.40;dh=.30*(R/3)**2.5;params=[tuple(p),tuple(p+[-dr,0]),tuple(p+[dr,0]),tuple(p+[0,-dh]),tuple(p+[0,dh])]
    return run(R,seed,params,n=8,h=.004,burn=4.,sample=8.,tag='round2')
if __name__=='__main__':
    with Pool(3)as p:list(p.starmap(run2,[(3,202612270711),(4,202612270712),(5,202612270713)]))
