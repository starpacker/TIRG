"""Cross-root variance-only second controls for actual unordered old triad data.
No physical acquisitions, no movie/time ordering. Exact continuous generator algebra.
"""
from static_A_channel_physical_diagnostic import *
from scipy.fft import fftn
def evaluate2(M,X,A):
 Y,KY=M.field(np.stack([X,M.K*X]));sq,ab,cube=M.modes(np.stack([Y*Y,Y*KY,Y**3]))
 act=M.g*(ab-.5*M.K*sq);pa=(m-float(M.rs[0]))*X-M.u*cube/6
 pa[:,M.i0]+=float(M.hs[0])
 b=pa+act-(M.K+m)*X
 B,KB=M.field(np.stack([b,b*M.K]));LP=(m-float(M.rs[0]))*b-M.u/2*M.modes(Y*Y*B)-M.u*M.N*X
 LA=M.g*(M.modes(B*KY+Y*KB)-M.K*M.modes(Y*B))
 # Laplace act only zero; none of the triad legs zero
 rows=[]
 for ids,rate,_,_ in A:
  z=X[:,ids];q=pa[:,ids];a=act[:,ids];v=b[:,ids]
  assert np.all(ids!=M.i0)
  raw=z.prod(axis=-1).real.mean(axis=-1)
  rp=0.;ra=0.;lrp=0.;lra=0.
  for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
   zi,zj,zk=z[:,:,i],z[:,:,j],z[:,:,k]
   qj,qk=v[:,:,j],v[:,:,k]
   rp+=q[:,:,i]*zj*zk
   ra+=a[:,:,i]*zj*zk
   # product cross derivatives, negative mass delta zero because all legs nonzero and sum zero
   jj=ids[:,j];kk=ids[:,k];nj=M.N-1-jj;nk=M.N-1-kk
   lrp+=LP[:,ids[:,i]]*zj*zk+q[:,:,i]*(qj*zk+zj*qk)-M.u*(sq[:,nk]*zk+sq[:,nj]*zj)
   # ∇β_i·∇X_j=2g c(-j,-k) X_-k, since i+j=-k
   c=-9*np.sum(M.keys[jj]*M.keys[kk],axis=1)
   lra+=LA[:,ids[:,i]]*zj*zk+a[:,:,i]*(qj*zk+zj*qk)+4*M.g*c*(abs(zk)**2+abs(zj)**2)
  rp=rp.real.mean(-1)/rate;ra=ra.real.mean(-1)/rate
  lp=lrp.real.mean(-1)/rate;la=lra.real.mean(-1)/rate
  rows.append(np.stack([raw,rp,ra,lp,la],axis=-1))
 return np.stack(rows,axis=-2)
def fixture():
 M=FieldStrang(3,*PARAM[3],H).model;A=setup(M);j=np.arange(M.N)-M.i0;X=(.012*np.cos(j)+.007j*np.sin(j))[None]
 d=evaluate2(M,X,A);b=M.drift_defect(X[None])[0]-M.q[0,0]*X
 eps=1e-4
 lp=(evaluate2(M,X+eps*b,A)-evaluate2(M,X-eps*b,A))/(2*eps)
 lap=np.zeros_like(d)
 for i in range(M.i0,M.N):
  if i==M.i0:
   v=np.zeros_like(X);v[:,i]=1;lap+=(evaluate2(M,X+eps*v,A)+evaluate2(M,X-eps*v,A)-2*d)/eps**2
  else:
   for a in (1,1j):
    v=np.zeros_like(X);v[:,i]=a/np.sqrt(2);v[:,M.N-1-i]=np.conj(a)/np.sqrt(2)
    lap+=(evaluate2(M,X+eps*v,A)+evaluate2(M,X-eps*v,A)-2*d)/eps**2
 err=np.max(abs((lp+lap)[...,1:3]-d[...,3:5]));print('FD L R_P R_A max err',err,flush=True);assert err<2e-5
def fit(a):
 # chain x record x channel x features. Regress only centered instantaneous variance on other root.
 z=a.reshape(-1,4,5);co=[]
 for i in range(4):
  y=z[:,i,1]+z[:,i,2];x=np.stack([z[:,i,0]-y,z[:,i,3],z[:,i,4]],axis=1)
  xc=x-x.mean(0);yc=y-y.mean();s=np.maximum(np.sqrt((xc*xc).mean(0)),1e-15);xx=xc/s
  c=np.linalg.solve(xx.T@xx+1e-5*len(xx)*np.eye(3),xx.T@yc)/s;co.append(c)
 return np.array(co)
def calc(a,coef,pre):
 y=a[...,1]+a[...,2];x=np.stack([a[...,0]-y,a[...,3],a[...,4]],axis=-1)
 z=y-(x*coef).sum(-1);old=y
 p=np.array([v[2]for v in pre]);w=np.array([v[3]for v in pre])
 v=np.stack([old.mean((0,1)),z.mean((0,1)),old.mean((0,1))/p,z.mean((0,1))/p,(old.mean((0,1))/p)*w,(z.mean((0,1))/p)*w],axis=-1)
 total=v[:,4:].sum(0);var_ratio=old.var((0,1),ddof=1)/np.maximum(z.var((0,1),ddof=1),1e-30)
 return v,total,var_ratio
def main():
 fixture();rows=[]
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre=setup(M);raw=[];sha=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];sha.append(rec['sha256']);data=np.load(f)['snapshots'];d=[]
   for lev in (0,1):
    X=data[lev];part=[];flat=X.reshape(-1,M.N)
    for i in range(0,len(flat),24):part.append(evaluate2(M,flat[i:i+24],pre))
    d.append(np.concatenate(part).reshape(X.shape[:2]+(4,5)).transpose(1,0,2,3))
   raw.append(d)
  for n,seed in enumerate(SEEDS[R]):
   coef=fit(raw[1-n][1])
   for lev in (0,1):
    a=raw[n][lev];v,total,vr=calc(a,coef,pre);jk=[calc(np.delete(a,j,axis=0),coef,pre)for j in range(len(a))]
    J=np.array([x[0]for x in jk]);JT=np.array([x[1]for x in jk]);se=np.sqrt((len(a)-1)*((J-J.mean(0))**2).mean(0));st=np.sqrt((len(a)-1)*((JT-JT.mean(0))**2).mean(0))
    row=dict(R=R,seed=seed,level=['coarse','fine'][lev],raw_sha256=sha[n],training_other_root=SEEDS[R][1-n],coefficients=coef.tolist(),point=v.tolist(),chain_jackknife_SE=se.tolist(),total_Gaussian_kernel_diagnostic=total.tolist(),total_SE=st.tolist(),variance_ratio=vr.tolist())
    rows.append(row);print(R,seed,lev,'ctrl2 ratios',v[:,3].tolist(),'sum',total.tolist(),'VR',vr.tolist(),flush=True)
  (P/'STATIC_A_CHANNEL_SECOND_CONTROL.json').write_text(json.dumps(dict(scope='approved unordered actual finite-step static full field, exact generator control with variance-only coefficient on other root; Gaussian kernel diagnostic NOT real current',columns=['1st control triad','2nd control triad','1st ratio','2nd ratio','1st Gaussian-kernel contribution','2nd Gaussian-kernel contribution'],triads=[x['triad']for x in T],rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
