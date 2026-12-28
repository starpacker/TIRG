"""Reference F4 cancels for frozen B weights; deterministic first increment trial.
No new physical data. Finite polynomial normal-order algebra and diagnostics."""
from mh_weak_B_prep_krylov import *
from mh_weak_B_short_time_selection import C as Cexact,tri as tri0
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as Fr
@lru_cache(None)
def rmap(k):
 # .7 x - N(x), normalized source z with old covariance v
 out=defaultdict(float);out[(k,)]+=.7*np.sqrt(v[k])
 for p in range(123):
  for q in range(123):
   r=ix.get(tuple(W[k]-W[p]-W[q]))
   if r is None:continue
   coef=-np.sqrt(v[p]*v[q]*v[r])/6
   out[key((p,q,r))]+=coef
   if p+q==122:out[(r,)]+=coef
   if p+r==122:out[(q,)]+=coef
   if q+r==122:out[(p,)]+=coef
 return out
def addprod(out,a,b,fac):
 for t,c in a.items():
  for u,d in b.items():
   for k,z in wickprod(t,u).items():out[k]+=fac*c*d*z
def kg(poly,n):
 return {t:c*np.prod(D0[list(t)])**n for t,c in poly.items()}
def scale(poly,A):
 return {t:A*c for t,c in poly.items()}
def canonical():
 # Use any canonical orbit; average over full physical cube after.
 T=tri0[0];out=defaultdict(float);lead=defaultdict(float)
 for l,r in enumerate(T):
  p,q=T[(l+1)%3],T[(l+2)%3];c=float(Cexact[l]);da=D0[p]*D0[q];db=D0[r]
  a={key((p,q)):np.sqrt(v[p]*v[q])};b={(r,):np.sqrt(v[r])}
  eb=scale(rmap(r),h);ea=defaultdict(float)
  addprod(ea,{(p,):np.sqrt(v[p])},rmap(q),h*D0[p]);addprod(ea,{(q,):np.sqrt(v[q])},rmap(p),h*D0[q])
  A=defaultdict(float);B=defaultdict(float)
  for j in range(4):
   for t,v0 in kg(ea,j).items():A[t]+=da**(3-j)*v0
   for t,v0 in kg(eb,j).items():B[t]+=db**(3-j)*v0
  addprod(out,a,B,c);addprod(out,b,A,-c)
  addprod(lead,a,b,c*(db**4-da**4))
 def orbit(p):
  out=defaultdict(float)
  for _,rid in rots:
   for t,c in p.items():
    out[key(tuple(rid[list(t)]))]+=.5*c/len(rots);out[key(tuple(rid[list(neg(t))]))]+=.5*c/len(rots)
  return {t:c for t,c in out.items()if abs(c)>1e-24}
 return orbit(out),orbit(lead)
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F=polynomial_F(tr,True);det,ref=canonical()
 # Exact scalar reference coefficient from rational frozen weights.
 D=[1-Fr(1,1000)*(Fr(k)+Fr(17,10))for k in (9,18,45)]
 # tri0[0] shell order follows definition in short-time code.
 Fcoef=sum(Cexact[l]*(D[l]**4-(D[(l+1)%3]*D[(l+2)%3])**4)for l in range(3))
 diff={t:F.get(t,0)-det.get(t,0)-ref.get(t,0) for t in set(F)|set(det)|set(ref)}
 print('ref coeff',float(Fcoef),'ref norm',gnorm(ref),'det',gnorm(det),'trial F',gnorm(F),'difference',gnorm(diff),flush=True)
 keys2=['det','actual_trial','difference'];polys=[det,F,diff];pre=[prepare_poly(p)for p in polys]
 rows=[]
 for root in (66301,66302):
  Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(10));sw=0.;res=np.zeros(3)
  for st in range(0,len(Z),8):
   zz=Z[st:st+8];x=realvec(zz)*np.sqrt(v)[None];_,_,U,quart=model(x);w=np.exp(.7*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w);p=np.column_stack([eval_poly(x/np.sqrt(v)[None],q)for q in pre]);res+=w@(p*p)
  row=dict(root=root,L2=dict(zip(keys2,np.sqrt(res/sw).tolist())));rows.append(row);print(row,flush=True)
 out=dict(scope='reference exact scalar cancellation and first-order deterministic trial diagnostic only',ref_coef_rational=str(Fcoef),reference_L2=gnorm(ref),det_L2=gnorm(det),Ftrial_L2=gnorm(F),residual_gauss_L2=gnorm(diff),rows=rows)
 (HERE/'MH_WEAK_B_PREP_REFERENCE_NULL.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
