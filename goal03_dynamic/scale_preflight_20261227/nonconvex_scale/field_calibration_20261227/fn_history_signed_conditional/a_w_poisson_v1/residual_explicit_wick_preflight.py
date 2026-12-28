"""Pure algebraic preflight of Rtilde−a0 explicit x-dependent remainder."""
from pathlib import Path
import sys,json,inspect,math
import numpy as np
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent/'a_w_gaussian_v1'))
import connected_graph_bound_preflight as cg
from gaussian_chaos_nominal import *
OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent
# Same exact original polynomial coefficients, subtract Gaussian x mean
# from high-degree3 kernel before all contractions; high5 disappears.
src=inspect.getsource(cg.moments).replace('def moments(beta,w):','def moments_center(beta,w):').replace('ww=var[i]*var[j]*var[k];v3=gram_poly(h3,ww)','h3[:,0]-=h3[:,0]+h3[:,2]*wk(2)+h3[:,4]*wk(4)\n ww=var[i]*var[j]*var[k];v3=gram_poly(h3,ww)')
ns=dict(cg.__dict__);exec(src,ns);fn=ns['moments_center']
if __name__=='__main__':
 old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];actual=json.load(open(OUT.parent/'a_w_gaussian_v1/R5_AW_ACTUAL_CONTRACTION_PREFLIGHT.json'))['rows'];rows=[]
 D={2:1.743719147264641,3:2.200418316719,4:2.998232766573,6:6.269708107235,8:14.0259484702}
 for i,a in enumerate(old):
  w=next(z['w_coeff']for z in wc if z['held']==i and z['config']=='energy'and z['reg']==.0001);v2,v3,c2,c3=fn(np.asarray(a['beta']),np.asarray(w));f4=actual[i]['f4']
  v4=np.array([0.,0.,(u/2)**2*f4['norm']]);v5=np.array([0.]);v={2:v2,3:v3,4:v4,5:v5};A={}
  for d in range(2,6):A[d,0]=A[d,d]=moment(square(v[d]))
  A[2,1]=c2;A[3,1]=A[3,2]=c3
  for k,ratio in enumerate(f4['contraction_ratios'],1):A[4,k]=A[4,0]*ratio
  for k in (1,2,3,4):A[5,k]=0.
  z=cg.full_bound(v,A);z.update(held=i,component_variance=[math.factorial(d)*moment(v[d])for d in range(2,6)],density_transfer={str(p):math.sqrt(q)*z['Gaussian_variance']**((1-2/p)/2)*z['L4_upper']**(2/p)for p,q in D.items()});rows.append(z);print(z,flush=True)
 (OUT/'R5_EXPLICIT_X_REMAINDER_PREFLIGHT.json').write_text(json.dumps(dict(scope='floating Gaussian algebra preflight only, not actual directed estimate, excludes δLpψ',rows=rows),indent=2)+'\n')
