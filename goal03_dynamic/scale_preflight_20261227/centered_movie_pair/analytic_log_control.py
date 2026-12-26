"""Analytic conditional first log-weight under stationary OU source; finite development only."""
from paired_movie import *
from scipy.fft import fftn,ifftn
# nu3 even quadratic kernel
aq=np.array([float((hd.e1+fh.P(k,(k,)))/2)for k in fh.vectors])
kvec=np.asarray(keys)
ix={tuple(x):i for i,x in enumerate(keys)}
didx=np.array([[ix.get(tuple(k-i),-1)for i in keys]for k in keys])
mask=didx>=0
safe=np.maximum(didx,0)
dk=np.zeros((N,N));dk[mask]=G*.5*(K[None,:]+K[safe]-K[:,None])[mask]-b/2
grididx=tuple(((kvec[:,None,:]-kvec[None,:,:])%13)[...,j]for j in range(3))
coords=tuple((kvec%13)[:,j]for j in range(3))
c1=float(q[0]-1-K[0]-b*b/2)
def covariances(dt):
 n=round(.016/dt);f=round(.004/dt);ts=np.arange(n+1);Tj=np.arange(5)*f
 C=np.exp(-q[:,None,None]*dt*abs(ts[:,None]-ts[None,:]))/q[:,None,None]
 C0=C.copy()
 for i,k in enumerate(obs):
  R=C[k][np.ix_(Tj,Tj)]+nu[i]*np.eye(5)
  U=C[k][:,Tj];C[k]-=U@np.linalg.solve(R,U.T)
 assert np.min(np.diagonal(C,axis1=1,axis2=2))>=-1e-12
 assert np.max(abs(C-C[:,::-1,::-1]))<1e-12
 return C
def stats(Y,v,r2):
 # conditional mean Y (B,N), variance v per proper complex mode; weighted norms of D_e,D_o.
 Yf=fields(Y);mu2=fftn(Yf**2,axes=(-3,-2,-1))/13**3
 vtot=v.sum()
 De,Do=centered_drift(Y[None]);De=De[0]-vtot*Y/2;Do=Do[0].copy();Do[:,61]+=np.sum((G*K-b/2)*v)
 # rank1 even matrix diagonal c1-vtot/2, quadratic multiplication -mean²/2.
 L=-.5*mu2[:,grididx[0],grididx[1],grididx[2]]
 L[:,np.arange(N),np.arange(N)]+=c1-vtot/2
 LE=np.sum(abs(L)**2*v[None,None,:],axis=2)
 # sum all ordered pair/triple tensor products of variance, no alias on retained output modes.
 grid=np.zeros((13,13,13));grid[coords]=v
 wfield=ifftn(grid)*13**3
 V2=fftn(wfield**2).real/13**3;V3=fftn(wfield**3).real/13**3
 QE=.5*np.sum(abs(Y[:,None,:])**2*V2[grididx][None],axis=2)
 CE=V3[coords]/6
 even=np.sum(r2[None,:]*(abs(De)**2+LE+QE+CE),axis=1)
 odd_lin=4*np.sum(dk[None]**2*np.abs(Y[:,safe])**2*v[None,None,:]*mask[None],axis=2)
 odd_quad=2*np.sum(dk**2*v[None,:]*v[safe]*mask,axis=1)
 odd=np.sum(r2[None,:]*(abs(Do)**2+odd_lin+odd_quad),axis=1)
 diag=(c1-vtot/2)-.5*np.mean(Yf**2,axis=(-3,-2,-1))
 return De,Do,diag,even+odd,Yf
def initpoly(Y,v,Yf):
 vtot=v.sum();dv=vtot-trq
 return np.sum(aq[None,:]*(abs(Y)**2+v[None,:]-1/q[None,:]),axis=1)-np.mean(Yf**4+6*dv*Yf**2+3*dv**2,axis=(-3,-2,-1))/24
def exact_signed(M,dt,C):
 n=len(M)-1;aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q);r=(1-aa)/(q*bb);r2=r*r;t=r/bb
 st=[stats(M[j],C[:,j,j],r2)for j in range(n+1)]
 E=[];S=[]
 for rev in (False,True):
  trans=list(range(n+1))[::(-1 if rev else 1)]
  j=trans[0];v=C[:,j,j];D,O,di,ds,Yf=st[j]
  e=initpoly(M[j],v,Yf)
  s=-.5*(dot(M[j],M[j])+v.sum()+b*b)
  for p,z in zip(trans,trans[1:]):
   D,O,di,ds,_=st[p]
   # μ_xi factor and covariance; E D_e(Yp) dot (Yz−aYp)
   mu=M[z]-aa*M[p];cov=C[:,p,z]-aa*C[:,p,p]
   e+=np.sum(t[None,:]*( (D.conj()*mu).real+di[:,None]*cov[None,:]),axis=1)-.5*ds
   s-=np.sum(t[None,:]*((M[p].conj()*mu).real+cov[None,:]),axis=1)
   s+=np.sum(r2[None,:]*((M[p].conj()*D).real+di[:,None]*C[:,p,p][None,:]),axis=1)+r2[61]*b*O[:,61].real
  E.append(e);S.append(s)
 return np.column_stack([.5*(E[0]-E[1]),.5*(S[0]-S[1]),.5*(S[0]+S[1])+2.2])
def evaluate_logs(Y,dt):
 n=len(Y)-1;aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q);r=(1-aa)/(q*bb)
 X=Y[:-1];z=(Y[1:]-aa*X)/bb
 D,O=centered_drift(X)
 E=part(X[0],0)-np.mean(fields(X[0])**4-6*trq*fields(X[0])**2+3*trq**2,axis=(-3,-2,-1))/24
 E+=np.sum(dot(r*D,z)-.5*(dot(r*D,r*D)+dot(r*O,r*O)),axis=0)
 S=-.5*(dot(X[0],X[0])+b*b)+np.sum(-dot(r*X,z)+dot(r*X,r*D)+r[61]**2*b*O[...,61].real,axis=0)
 return np.column_stack([E,S])
def run_control(seed,outer=24,pairs=8,dt=.001):
 rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt);C=covariances(dt)
 vals=[];checks=[];start=time.time()
 for i in range(0,outer,4):
  B=min(4,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
  sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
  pred=exact_signed(M,dt,C)
  rows=[]
  for j in range(pairs):
   hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
   p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
   Y=np.concatenate([M+H,M-H,M[::-1]+H,M[::-1]-H],axis=1)
   p1,p2,q1,q2=np.split(evalpath(Y,dt),4)
   l1,l2,k1,k2=np.split(evaluate_logs(Y,dt),4)
   raw=(p1+p2-q1-q2)/4;log=(l1+l2-k1-k2)/4;ctrl=log-pred[:,:2]
   centered=raw[:,1]+2.2*raw[:,0]
   # analytic first-degree log control for signed density; derivative can reuse its conditional-null with estimated common score.
   rows.append(np.column_stack([raw[:,0],raw[:,0]-ctrl[:,0],centered,centered-ctrl[:,1]-pred[:,2]*ctrl[:,0],ctrl[:,0],ctrl[:,1],pred[:,2]*ctrl[:,0]]))
  vals.append(np.stack(rows,axis=1));checks.append(pred)
 V=np.concatenate(vals);P=np.concatenate(checks)
 sd=V.var(axis=1,ddof=1).mean(axis=0);out=dict(scope='exact analytic Gaussian conditional mean for degree<=6 log weight ignoring known radial stabilizer; control zero mean under discrete OU dev reference, not true stationary KL',seed=seed,outer=outer,pairs=pairs,dt=dt,probe_variance=sd.tolist(),density_gain=float(sd[0]/sd[1]),mass_derivative_gain=float(sd[2]/sd[3]),control_mean=V[:,:,4:].mean(axis=(0,1)).tolist(),control_SE=(V[:,:,4:].mean(axis=1).std(axis=0,ddof=1)/np.sqrt(len(V))).tolist(),elapsed=time.time()-start)
 np.savez_compressed(here/f'analytic_{seed}.npz',values=V,pred=P)
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 ret=[]
 for seed,dt in [(202612270460,.001),(202612270461,.0005)]:
  ret.append(run_control(seed,24,6,dt));(here/'analytic_log_control.json').write_text(json.dumps(ret,indent=2)+'\n')
