"""Actual MH prep pair separation and gauge-invariance diagnostic for frozen four-step trials.
Static mathematical source cubature only; no physical trajectories or certified sign.
"""
from mh_weak_B_dual_residual import *
def compute(trial,dual,root,lg):
 Y=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));H=trial['hcontrolled_all']
 Hmat=np.zeros((3,4));CG=np.zeros((3,4));CH=np.zeros(3);CHg=np.zeros(3);correction=np.zeros(3);sw=0.;F2=0.;Fmean=0.
 # exact reference expectation of preparation test × every invariant basis member
 Cs=[cp_exact(S,trial[f'{l}_1_AA'][4],trial[f'{l}_1_OO'][4])for l,S in enumerate(sectors)]
 for st in range(0,len(Y),64):
  x=realvec(Y[st:st+64])*np.sqrt(v)[None];G,f,U,quart=model(x)
  w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);F=feat(x);hh=F@H.T;ch=F@chi_coeff;dch=-h/2*np.sum((G*f.conj()).real,axis=1);sw+=sum(w)
  p=np.zeros(len(x))
  for l,S in enumerate(sectors):
   z0=cp_arr(x,S,trial[f'{l}_1_AA'][4],trial[f'{l}_1_OO'][4])/(S['a_scale']*S['b_scale']);p+=cw[l]*z0
   Hmat[l]+=np.sum((w*z0)[:,None]*hh,axis=0);CG[l]+=z0@hh
   CH[l]+=np.sum(w*z0*ch);CHg[l]+=z0@ch;correction[l]+=np.sum(w*z0*dch)
  F2+=w@(p*p);Fmean+=w@p
 prep=[];prepR=[];chi=[]
 for l,S in enumerate(sectors):
  scale=S['a_scale']*S['b_scale'];p=Hmat[l]/sw-CG[l]/len(Y)+(Cs[l]@H.T)/scale
  ch=CH[l]/sw-CHg[l]/len(Y)+(Cs[l]@chi_coeff)/scale+correction[l]/sw
  prep.append(p.tolist());chi.append(ch);prepR.append((p-ch).tolist())
 p=np.array(cw)@np.array(prep);r=np.array(cw)@np.array(prepR)
 cpJ=sum(cw[l]*float(dual[f'{l}_circ_J'])/(S['a_scale']*S['b_scale'])for l,S in enumerate(sectors))
 cpR=sum(cw[l]*float(dual[f'{l}_circ_R'])/(S['a_scale']*S['b_scale'])for l,S in enumerate(sectors))
 return dict(root=root,nodes=len(Y),prep_J_legs=prep,prep_R_legs=prepR,chi_legs=chi,prep_J_by_frame=p.tolist(),prep_R_by_frame=r.tolist(),
             J_circulation=cpJ,R_circulation=cpR,J_outer=float(cpJ+(p[0]+p[3])/2),J_inner=float(cpJ+(p[1]+p[2])/2),
             R_outer=float(cpR+(r[0]+r[3])/2),R_inner=float(cpR+(r[1]+r[2])/2),paired_prep_difference=float((p[0]+p[3]-p[1]-p[2])/2),
             prep_variational_test_norm_L2=math.sqrt(F2/sw),prep_test_mean=Fmean/sw,gauge_defect=float(cpJ+p.mean()-cpR-r.mean()))
if __name__=='__main__':
 trial=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');dual=np.load(HERE/'MH_WEAK_B_DUAL_TRIAL.npz');out=[]
 for root,lg in ((197501,11),(197502,11),(197503,12)):
  r=compute(trial,dual,root,lg);out.append(r);print(json.dumps(r),flush=True)
  with open(HERE/'MH_WEAK_B_PAIRED_PREPARATION.json','w')as f:json.dump(dict(scope='actual static source cubature and projected propagation; not a population response certificate',runs=out),f,indent=2)
