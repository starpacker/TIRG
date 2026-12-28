"""Actual MH conditional polynomial propagation via exact OU-inverse Gaussian IBP.
Mathematical static integration, no physical path acquisition.
"""
from mh_weak_B_charged_residual import *
def gate(x,y,G,U):
 Gy,fy,Uy,_=model(y)
 loga=U-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*G)**2,axis=1)/(4*h)
 alpha=np.exp(np.minimum(0.,loga));u=y-x-h*Gy
 grad=.5*(G-Gy+Q[None]*u+proj(field(y)**2*field(u))/2)
 return alpha,2*h*grad/np.sqrt(v)[None],loga<0
def derivative_ou(m,u,d,S):
 p,q=S['pairs'].T
 e=m[:,p]*d[:,q]+d[:,p]*m[:,q]+.5*(u[:,p]*d[:,q]+d[:,p]*u[:,q])
 i,j,k=S['triples'].T
 # derivative of first and second Gaussian chaos terms and third actual Wick chaos.
 acc=np.zeros((len(m),len(i)),complex)
 for p,q,r in ((i,j,k),(j,k,i),(k,i,j)):
  acc+=d[:,p]*(m[:,q]*m[:,r]+.5*(m[:,q]*u[:,r]+u[:,q]*m[:,r])+u[:,q]*u[:,r]/3)
  acc+=d[:,p]*((q+r==122)*(2*h/v[q]-1-(2*h/v[q])/3))[None]
 o=np.add.reduceat(acc,S['starts'],axis=1)/S['counts']
 return e,np.column_stack((d[:,S['rid']],o))
def audit_derivative(S):
 # Compare actual directional derivative of Hermite inverse polynomial against finite difference
 rs=np.random.default_rng(98271);m=realvec(rs.standard_normal((3,123)))*.1;u=realvec(rs.standard_normal((3,123)))*.2;d=realvec(rs.standard_normal((3,123)))*.001
 def inv(m,u,S):
  p,q=S['pairs'].T;e=m[:,p]*u[:,q]+u[:,p]*m[:,q]+u[:,p]*u[:,q]/2
  i,j,k=S['triples'].T
  a=u[:,i]*u[:,j]*u[:,k]/3
  for p,q,r in ((i,j,k),(j,k,i),(k,i,j)):
   a+=u[:,p]*m[:,q]*m[:,r]+m[:,p]*u[:,q]*u[:,r]/2
   a+=(q+r==122)[None]*((2*h/v[q]-1-2*h/v[q]/3)[None]*u[:,p]-(2*h/v[q])[None]*m[:,p]/2)
  return e,np.column_stack((u[:,S['rid']],np.add.reduceat(a,S['starts'],axis=1)/S['counts']))
 dh=1e-4;pp=inv(m,u+dh*d,S);mm=inv(m,u-dh*d,S);v0=derivative_ou(m,u,d,S)
 err=max(np.max(abs((p-q)/(2*dh)-r))for p,q,r in zip(pp,mm,v0));assert err<1e-10;return float(err)
def run(root,lg,trial):
 Z=ndtri(qmc.Sobol(369,scramble=True,seed=root).random_base2(lg))
 stats=np.zeros((3,2,2,3,4));sw=0.
 for st in range(0,len(Z),16):
  zz=Z[st:st+16];x=realvec(zz[:,:123])*np.sqrt(v)[None];G,f,U,quart=model(x);m=x-h*G;w=np.exp(a*np.sum(abs(x)**2,axis=1)/2-quart/24);sw+=sum(w)
  z=x/np.sqrt(v)[None];zm=m/np.sqrt(v)[None];pairs=[]
  for j in range(2):
   v0=math.sqrt(2*h)*realvec(zz[:,123*(j+1):123*(j+2)])
   pair=[]
   for y in (m+v0,m-v0):
    ap,d,ind=gate(x,y,G,U);pair.append((y/np.sqrt(v)[None],ap,d,ind))
   pairs.append(pair)
  for l,S in enumerate(sectors):
   for rid in rotids:
    e,o=feat_sector(z[:,rid],S);em,om=qmean_sector(zm[:,rid],S);cond=[]
    for pair in pairs:
     old=[em.copy(),om.copy()];new=[em.copy(),om.copy()]
     for y,al,d,ind in pair:
      ep,op=feat_sector(y[:,rid],S);de,do=derivative_ou(zm[:,rid],y[:,rid]-zm[:,rid],d[:,rid],S)
      beta=(1-al)[:,None]/2;aj=(al*ind)[:,None]/2
      old[0]+=beta*(e-ep);old[1]+=beta*(o-op)
      new[0]+=beta*(e-em)+aj*de;new[1]+=beta*(o-om)+aj*do
     cond.append((old,new))
    for j in range(2): # raw gate residual vs Gaussian integration by parts, same fixed controlled trial
     for p,(F0,sc) in enumerate(((e,S['a_scale']),(o,S['b_scale']))):
      A=trial[f'{l}_1_{("AA","OO")[p]}']
      E1=(cond[0][j][p]@A[:4].T-F0@A[1:].T)/sc;E2=(cond[1][j][p]@A[:4].T-F0@A[1:].T)/sc
      ss=np.stack((.5*(abs(E1)**2+abs(E2)**2),.5*(abs(E1)**4+abs(E2)**4),(E1.conj()*E2).real),axis=1)
      stats[l,j,p]+=np.sum(w[:,None,None]*ss,axis=0)/len(rotids)
 stats/=sw;rows=[]
 for l in range(3):
  methods=[]
  for j in range(2):
   obs=[]
   for p in range(2):
    s=stats[l,j,p];obs.append(dict(Jensen_L2=np.sqrt(s[0]).tolist(),Jensen_L4=np.sqrt(np.sqrt(s[1])).tolist(),cross_L2_sq_display=s[2].tolist()))
   methods.append(dict(method=('antithetic_gate','OU_Stein')[j],observables=obs))
  rows.append(dict(leg=l,methods=methods))
 return dict(root=root,nodes=len(Z),legs=rows)
if __name__=='__main__':
 aerr=[audit_derivative(S)for S in sectors];print('OU derivative algebra',aerr,flush=True)
 trial=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');out=[]
 for root in (9651,9652):
  r=run(root,9,trial);out.append(r);print(json.dumps(r),flush=True);(HERE/'MH_WEAK_B_CHARGED_STEIN.json').write_text(json.dumps(dict(scope='static mathematical conditional polynomial residual diagnostic using exact OU inverse integration by parts; not a certified population error',directional_derivative_check=aerr,runs=out),indent=2)+'\n')
