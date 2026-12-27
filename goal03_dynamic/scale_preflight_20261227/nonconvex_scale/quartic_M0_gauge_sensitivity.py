"""Auxiliary hidden-coordinate gauge choice for first stationary error operator.
No physical parameter or camera changes; numerical reference only."""
from quartic_joint_first_error_operator import *
from scipy.optimize import minimize_scalar
def run17():
   t=time.time();w0,A0,rot,L=run(0.,False);w1,A1,_,_=run(41.2,False);ws=sorted(set(w0)|set(w1));ii={w:i for i,w in enumerate(ws)}
   a=np.zeros((len(ws),A0.shape[1]));b=a.copy()
   a[[ii[w]for w in w0]]=A0;b[[ii[w]for w in w1]]=A1;b=(b-a)/41.2
   def wgt(w):
      m=len({tuple(sorted(g[list(w)]))for g in rot})
      return np.prod([1/q[k]for k in w])*__import__('math').prod(factorial(k)for k in Counter(w).values())/m
   weights=np.sqrt([wgt(w)for w in ws]);Y=weights[:,None]*(a@L);Z=weights[:,None]*(b@L)
   # Gram dimension 245; calculate spectral norm using smaller row Gram.
   H0=Y@Y.T;H1=Y@Z.T+Z@Y.T;H2=Z@Z.T
   def op(c):return float(np.sqrt(max(0,np.linalg.eigvalsh(H0+c*H1+c*c*H2)[-1])))
   def hs(c):return float(np.linalg.norm(Y+c*Z))
   chs=-np.sum(Y*Z)/np.sum(Z*Z);sp=minimize_scalar(op,method='bounded',bounds=(-50,100),options={'xatol':1e-9})
   vals=[dict(c=float(c),op=op(c),HS=hs(c))for c in [0.,10.,20.,30.,41.2,50.,65.,chs,sp.x]]
   out=dict(scope='hidden-coordinate numerical gauge sensitivity of reference M0; physical source fixed',gauge_hs_opt=float(chs),gauge_op_opt=float(sp.x),rows=vals,elapsed=time.time()-t)
   (here/'quartic_M0_gauge_sensitivity.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
   np.savez_compressed(here/'quartic_M0_gauge_sensitivity.npz',words=np.array([list(w)+[-1]*(5-len(w))for w in ws]),rank=np.array(list(map(len,ws))),A0=a,A1=b,L=L)
if __name__=='__main__':run17()
