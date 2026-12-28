"""Original true MH B triad antisymmetric kernel matrix elements by static Gaussian cubature.
Four-step propagation is Gaussian proxy diagnostic only, not actual response certificate."""
from mh_weak_B_passive_galerkin import *
from mh_weak_B_galerkin_control import a,v,D0,sig2
# complete ordered B orbit, canonical unique shell order p,q,r.
tri=np.array(sorted(set((a,b,c) for a,b,c in groups[(1,2,5)] if K[a]==9 and K[b]==18 and K[c]==45)))
assert len(tri)>0
def tensor(X,Y):
 # a=product of other two legs, b=singled leg; time-antisymmetric on the accepted pair.
 z=X[:,tri];w=Y[:,tri]
 return np.stack([(z[:,:, (l+1)%3]*z[:,:, (l+2)%3]*w[:,:,l]-w[:,:, (l+1)%3]*w[:,:, (l+2)%3]*z[:,:,l]).real.mean(1) for l in range(3)],1)
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));sumw=0.;real=np.zeros(3);gauss=np.zeros(3);raw=[]
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])*np.sqrt(v)[None];eta=realvec(zz[:,123:]);G,f,U,quart=model(x)
  y=x-h*G+math.sqrt(2*h)*eta;Gy,fy,Uy,_=model(y)
  alpha=np.exp(np.minimum(0.,U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)))
  tf=.5*np.sum((f.conj()*(y-x+h*G)).real,axis=1);tr=.5*np.sum((fy.conj()*(x-y+h*Gy)).real,axis=1)
  w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24)
  val=.5*tensor(x,y)*(alpha*(tf-tr))[:,None];real+=w@val;sumw+=sum(w)
  yg=D0[None]*x+np.sqrt(sig2)[None]*eta;_,fyg,_,_=model(yg)
  tfg=h*np.sum((f.conj()*(yg-D0[None]*x)).real/sig2[None],axis=1);trg=h*np.sum((fyg.conj()*(x-D0[None]*yg)).real/sig2[None],axis=1)
  gauss+=np.sum(.5*tensor(x,yg)*(tfg-trg)[:,None],axis=0)
 # Analytic reference B: one pair's derivative = E[a B b]-E[b B a]
 # E[a f_b] = 2*c(other legs)*v_other1*v_other2
 # E[b derivative a(y)] = h * sum 2*c * D(other leg)*v_... .
 pqr=tri[0];bg=[];lina=[];quad=[]
 for l in range(3):
  b=pqr[l];p=pqr[(l+1)%3];q=pqr[(l+2)%3]
  cf=lambda j,k:-.18*float(W[j]@W[k])
  bg.append(2*h*(cf(p,q)*v[p]*v[q]-cf(b,q)*D0[q]*v[b]*v[q]-cf(b,p)*D0[p]*v[b]*v[p]))
  lina.append(D0[b]);quad.append(D0[p]*D0[q])
 bg=np.array(bg);la=np.array(quad);lb=np.array(lina)
 # Fixed deterministic proxy combination: annihilate preparation coefficient, unit vector along circulation.
 pre=lb**4-la**4;prop=sum(la**j*lb**(3-j) for j in range(4));tar=prop*bg;c=tar-pre*(pre@tar)/(pre@pre);c/=np.linalg.norm(c)
 vals=real/sumw;g=gauss/len(Z);ctrl=vals-g+bg
 return dict(root=root,nodes=len(Z),orbit=len(tri),signed_real=vals.tolist(),gaussian_cubature=g.tolist(),gaussian_exact=bg.tolist(),controlled=ctrl.tolist(),proxy_prep_coeff=pre.tolist(),proxy_prop_coeff=prop.tolist(),fixed_witness=c.tolist(),raw_proxy=float(c@(prop*vals)),controlled_proxy=float(c@(prop*ctrl)),gaussian_proxy=float(c@(prop*bg)))
if __name__=='__main__':
 out=[]
 for root,lg in ((8351,12),(8352,12),(8353,13)):
  r=run(root,lg);out.append(r);print(json.dumps(r),flush=True);(HERE/'MH_WEAK_B_EDGE_WITNESS.json').write_text(json.dumps(dict(scope='original true MH one-edge antisymmetric static pair matrix cubature; 4-step Gaussian proxy not physical proof',runs=out),indent=2)+'\n')
