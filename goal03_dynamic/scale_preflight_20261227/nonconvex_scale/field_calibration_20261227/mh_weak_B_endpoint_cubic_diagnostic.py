"""Alternative full-movie reversal-odd endpoint cubic at existing B geometry.
No physical acquisition; conditional mathematical proxy only."""
from mh_weak_B_prep_krylov import *
def make_cube():
 S=sectors[0];p=key(tuple(neg(tuple(S['pairs'][S['ia']])))+(S['rid'],));C=defaultdict(float)
 for _,r in rots:
  for t in (p,neg(p)):C[key(tuple(r[list(t)]))]+=.5/len(rots)
 return dict(C)
def trial():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');M,D,b=[tr[k]for k in ('h_M','h_D','h_b')];H=np.zeros((65,len(b0)));K=np.eye(len(b0))-solve(M,D,assume_a='pos');s=solve(M,b,assume_a='pos')
 for j in range(64):H[j+1]=K@H[j]+s
 C=make_cube();maps=base_maps();co=np.array([inner(C,p)/inner(p,p) for p in maps]);assert gnorm({t:C[t]-sum(co[j]*p.get(t,0.)for j,p in enumerate(maps))for t in C})<1e-10
 v=H[[48,52,56,60,64]]@M@co
 print('times values',v,'difference',v[-1]-v[0],flush=True)
 return tr,C,H,K,s,co,v
if __name__=='__main__':
 tr,C,H,K,s,co,v=trial();rows=[]
 for root in (66121,66122):
  Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(10));sw=0.;ans=np.zeros(5)
  for st in range(0,len(Z),32):
   x=realvec(Z[st:st+32])*np.sqrt(v0 if False else __import__('mh_weak_B_prep_krylov').v)[None];_,_,U,quart=model(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w);P=feat(x);cc=P@co
   ans+=w@(cc[:,None]*(P@H[[48,52,56,60,64]].T))
  y=ans/sw;row=dict(root=root,means=y.tolist(),difference=float(y[-1]-y[0]));rows.append(row);print(row,flush=True)
 (HERE/'MH_WEAK_B_ENDPOINT_CUBIC_DIAGNOSTIC.json').write_text(json.dumps(dict(scope='mathematical fixed trial only, new analytic endpoint witness, no physical acquisition',times=[48,52,56,60,64],gaussian_trial_means=v.tolist(),gaussian_trial_difference=float(v[-1]-v[0]),cube_L2=gnorm(C),rows=rows),indent=2)+'\n')
