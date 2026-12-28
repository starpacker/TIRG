"""Independent mathematical conditional-residual audit for actual MH four-step Galerkin.
Gaussian proposal expectation exact for retained polynomials; antithetic gate correction.
No new physical trajectories and no strict population norm.
"""
from mh_weak_B_four_step_charged import *
def qmean_sector(m,S):
 # Actual candidate y=m+sqrt(2h)eta. Wick cubic basis is normalized wrt v.
 e,o=feat_sector(m,S);cs=S['counts'];i,j,k=S['triples'].T
 correction=np.add.reduceat(2*h*((i+j==122)/v[i]+(i+k==122)/v[i]+(j+k==122)/v[j]),S['starts'])/cs
 o[:,1:]+=m[:,S['rid'],None]*correction[None];return e,o
def alpha_for(x,y,G,U):
 Gy,fy,Uy,_=model(y)
 a=np.exp(np.minimum(0.,U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)))
 return a
def calc(root,lg,trial):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg))
 stats=[[[None]*2 for j in range(3)]for l in range(3)];sw=0.
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[]
  for j in range(2):
   v0=math.sqrt(2*h)*realvec(zz[:,123*(j+1):123*(j+2)])
   yp=m+v0;ym=m-v0;ap=alpha_for(x,yp,G,U);am=alpha_for(x,ym,G,U)
   pairs.append((yp/np.sqrt(v)[None],ym/np.sqrt(v)[None],1-ap,1-am))
  for l,S in enumerate(sectors):
   for rid in rotids:
    e,o=feat_sector(z[:,rid],S);em,om=qmean_sector(zm[:,rid],S);cond=[]
    for yp,ym,rp,rm in pairs:
     ep,op=feat_sector(yp[:,rid],S);en,on=feat_sector(ym[:,rid],S)
     cond.append([em+.5*(rp[:,None]*(e-ep)+rm[:,None]*(e-en)),om+.5*(rp[:,None]*(o-op)+rm[:,None]*(o-on))])
    for j in range(3):
     for p,(F0,sc) in enumerate(((e,S['a_scale']),(o,S['b_scale']))):
      A=trial[f'{l}_{j}_{("AA","OO")[p]}'];E1=(cond[0][p]@A[:4].T-F0@A[1:].T)/sc;E2=(cond[1][p]@A[:4].T-F0@A[1:].T)/sc
      # conditional estimator pair: Jensen upper in expectation, independent pair cross=actual L2 residual in expectation.
      rr=np.stack((.5*(abs(E1)**2+abs(E2)**2),.5*(abs(E1)**4+abs(E2)**4),(E1.conj()*E2).real),axis=1)
      ss=np.sum(w[:,None,None]*rr,axis=0)/len(rotids)
      stats[l][j][p]=ss if stats[l][j][p] is None else stats[l][j][p]+ss
 out=[]
 for l in range(3):
  methods=[]
  for j in range(3):
   out0=[]
   for p in range(2):
    ss=stats[l][j][p]/sw
    out0.append(dict(observable=('quadratic','linear_cubic')[p],Jensen_L2=np.sqrt(ss[0]).tolist(),Jensen_L4=np.sqrt(np.sqrt(ss[1])).tolist(),cross_L2_sq_display=ss[2].tolist(),cross_positive_L2=np.sqrt(np.maximum(0,ss[2])).tolist()))
   methods.append(dict(method=('actual_raw','actual_Gaussian_control','Gaussian_exact')[j],residuals=out0))
  out.append(dict(leg=l,methods=methods))
 return dict(root=root,source_nodes=len(Z),rotations=len(rotids),legs=out)
if __name__=='__main__':
 trial=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
 out=[]
 for root in (9651,9652):
  r=calc(root,10,trial);out.append(r);print(json.dumps(r),flush=True);(HERE/'MH_WEAK_B_CHARGED_RESIDUAL.json').write_text(json.dumps(dict(scope='independent mathematical static conditional audit; no strict population bound or actual physical path acquisitions',runs=out),indent=2)+'\n')
