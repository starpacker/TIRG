"""Exact full cubic-group projection of the frozen preparation test polynomial.
Gaussian Wick expansion and reference Krylov; no physical trajectories.
"""
from mh_weak_B_preparation_dual import *
def polynomial_F(trial,full=True):
 poly=defaultdict(float)
 for l,S in enumerate(sectors):
  sc=cw[l]/(S['a_scale']*S['b_scale'])
  A=trial[f'{l}_1_AA'][4];O=trial[f'{l}_1_OO'][4];a=tuple(S['pairs'][S['ia']]);r=S['rid']
  base=defaultdict(float)
  for j,co in enumerate(O):
   for t,coef in S['o_maps'][j].items():
    for k,c in wickprod(neg(a),t).items():base[k]+=sc*co*coef*c
  for j,co in enumerate(A):
   for k,c in wickprod(neg(tuple(S['pairs'][j])),(r,)).items():base[k]-=sc*co*c
  # real part then full physical orthogonal cubic group average, not subset.
  sym=defaultdict(float)
  for t,c in base.items():sym[t]+=.5*c;sym[neg(t)]+=.5*c
  rr=[v[1]for v in rots] if full else rotids
  for rid in rr:
   for t,c in sym.items():poly[key(tuple(rid[list(t)]))]+=c/len(rr)
 return {t:c for t,c in poly.items()if abs(c)>1e-20}
def unwick(t):
 # normal ordering by all internal disjoint matchings, sign (-1)^number pairs.
 out=defaultdict(float)
 def rec(left,remain,sg):
  if not left:out[key(remain)]+=sg;return
  p=left[0];rec(left[1:],remain+(p,),sg)
  for i,q in enumerate(left[1:]):
   if p+q==122:rec(left[1:i+1]+left[i+2:],remain,-sg)
 rec(t,(),1.);return out
def prepare_poly(poly,s=0):
 raw=defaultdict(float)
 for t,c in poly.items():
  c*=np.prod(D0[list(t)])**s
  for k,n in unwick(t).items():raw[k]+=c*n
 out=[]
 for degree0 in (1,3,5):
  tt=[k for k,c in raw.items()if len(k)==degree0 and abs(c)>1e-20]
  out.append((np.array(tt,int).reshape(-1,degree0),np.array([raw[k]for k in tt])))
 return out
def eval_poly(z,pre):
 out=np.zeros(len(z),complex)
 for t,c in pre:
  if len(t)>0:
   tmp=np.ones((len(z),len(t)),complex)
   for j in range(t.shape[1]):tmp*=z[:,t[:,j]]
   out+=tmp@c
 return out.real
def gnorm(p):return math.sqrt(sum(c*c*norm(t) for t,c in p.items()))
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz')
 half=polynomial_F(tr,False);full=polynomial_F(tr,True);p1=prepare_poly(half);p2=prepare_poly(full)
 # full-orbit chi feature projection known exactly in Gaussian invariant basis.
 exact_ref=sum(cw[l]*cp_exact(S,tr[f'{l}_1_AA'][4],tr[f'{l}_1_OO'][4])/(S['a_scale']*S['b_scale'])for l,S in enumerate(sectors))
 g0=math.sqrt(float(exact_ref@np.linalg.solve(M0,exact_ref)))
 print('num Wick',len(half),len(full),'Gauss L2',gnorm(half),gnorm(full),'projection norm',g0,flush=True)
 rows=[]
 for root in (197501,197502,197503):
  Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(10));sw=0.;s2=np.zeros(2);CC=np.zeros((2,len(b0)))
  for st in range(0,len(Z),8):
   zz=Z[st:st+8];x=realvec(zz)*np.sqrt(v)[None];z=x/np.sqrt(v)[None];Y=field(x);w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-np.mean(Y**4,axis=(1,2,3))/24);f0=feat(x)
   aa=eval_poly(z,p1);bb=eval_poly(z,p2)
   if st==0:assert max(abs(aa-test(tr,x)))<1e-10
   s2+=w@np.stack((aa*aa,bb*bb),axis=1);CC[0]+=f0.T@(w*aa);CC[1]+=f0.T@(w*bb);sw+=sum(w)
  M=tr['h_M'];C=CC/sw;v2=s2/sw
  rows.append(dict(root=root,nodes=len(Z),test_L2=np.sqrt(v2).tolist(),projected_L2=[math.sqrt(max(0,c@np.linalg.solve(M,c)))for c in C],residual_L2=[math.sqrt(max(0,s-c@np.linalg.solve(M,c)))for s,c in zip(v2,C)]))
  print(rows[-1],flush=True)
 out=dict(scope='full cubic symmetry exact polynomial projection; actual Gibbs static mathematical quadrature diagnostic',gaussian_half_norm=gnorm(half),gaussian_full_norm=gnorm(full),gaussian_projection_norm=g0,wick_counts=[len(half),len(full)],runs=rows)
 (HERE/'MH_WEAK_B_PREP_FULL_ORBIT.json').write_text(json.dumps(out,indent=2)+'\n')
 np.savez_compressed(HERE/'MH_WEAK_B_PREP_FULL_ORBIT_TRIAL.npz',**{f'{degree}_{k}':v for degree,(tt,c)in enumerate(p2)for k,v in [('tuples',tt),('coeff',c)]})
if __name__=='__main__':main()
