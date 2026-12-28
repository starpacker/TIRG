"""Frozen Gaussian reference inverse family; fit convex coefficients on mathematical training only."""
from mh_weak_B_prep_full_orbit import *
from scipy.optimize import minimize
# D0 originally 1-h*(K+1.7); source normal basis fixed. Only reference trial changes.
bs=np.array([1.2,1.7,2.2,2.7,3.2,4.0,5.0])
def maps(F):
 out=[];K0=(1-D0)/h-1.7
 for b in bs:
  D=1-h*(K0+b)
  psi={t:c/(1-np.prod(D[list(t)]))for t,c in F.items()}
  out.append(psi)
 return out
def packpoly(maps):
 from mh_weak_B_prep_krylov import pack
 return pack(maps)
def evals(z,p):
 from mh_weak_B_prep_krylov import ev
 return ev(z,p)
def collect(F,ps,root,lg):
 # use actual same candidate antithetic samples; each approximate residual
 # K ψ_b −ψ_b + F. Reference conditional mean vector for all b is ψ_b−F.
 pre=packpoly(ps);fp=prepare_poly(F);Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg));acc=[];ww=[]
 for st in range(0,len(Z),8):
  zz=Z[st:st+8];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);z=x/np.sqrt(v)[None];P=evals(z,pre);F0=eval_poly(z,fp);pairs=[]
  for j in (1,2):
   eta=realvec(zz[:,123*j:123*(j+1)]);sumd=np.zeros_like(P)
   for sig in (1,-1):
    y=m+sig*math.sqrt(2*h)*eta;cc=cond(x,G,f,U,y);alpha=cc[1];dy=evals(y/np.sqrt(v)[None],pre)-P
    sumd+=.5*alpha[:,None]*dy
   pairs.append(F0[:,None]+sumd)
  acc.append(np.stack(pairs));ww.append(w)
 R=np.concatenate(acc,axis=1);w=np.concatenate(ww);w/=w.sum();A=.5*(R[0].T@(w[:,None]*R[1])+R[1].T@(w[:,None]*R[0]));B=.5*(R[0].T@(w[:,None]*R[0])+R[1].T@(w[:,None]*R[1]))
 return A,B
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F=polynomial_F(tr,True);ps=maps(F)
 A,B=collect(F,ps,65221,9);V,W=collect(F,ps,65222,9)
 # convex combination (sum1, no extrapolation) around correct F. Validate.
 opts=[]
 for G,label in [(B,'jensen'),(A,'cross')]:
  G=(G+G.T)/2
  fun=lambda q:float(q@G@q)*1e12;jac=lambda q:2*G@q*1e12
  sol=minimize(fun,np.eye(len(bs))[1],jac=jac,method='SLSQP',bounds=[(0,1)]*len(bs),constraints={'type':'eq','fun':lambda q:q.sum()-1,'jac':lambda q:np.ones(len(q))},options={'maxiter':1000,'ftol':1e-12})
  if sol.success:opts.append((label,sol.x))
 opts.extend([(str(b),q)for b,q in zip(bs,np.eye(len(bs)))])
 best=min(opts,key=lambda z:max(0,float(z[1]@V@z[1]))+.05*float(z[1]@W@z[1]))
 print('validation',[(s,q.tolist(),float(q@V@q),float(q@W@q))for s,q in opts],'chosen',best[0],flush=True)
 rows=[]
 for root in (65223,65224):
  a0,b0=collect(F,ps,root,9);q=best[1];e=np.eye(len(bs))[1]
  row=dict(root=root,reference_cross=float(e@a0@e),reference_jensen=float(e@b0@e),chosen_cross=float(q@a0@q),chosen_jensen=float(q@b0@q))
  rows.append(row);print(row,flush=True)
 (HERE/'MH_WEAK_B_PREP_POISSON_MASS_FAMILY.json').write_text(json.dumps(dict(scope='mathematical reference trial fit and independent diagnostic only',b=bs.tolist(),chosen=best[0],weights=best[1].tolist(),validation=[dict(label=s,weights=q.tolist(),cross=float(q@V@q),jensen=float(q@W@q))for s,q in opts],rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
