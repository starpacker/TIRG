"""Exact Gaussian expectation of squared high Wick corrector and Stein comparison.
Reference algebra; actual law not assumed Gaussian. No dynamics.
"""
from static_wick_high_corrector import prep,evaluate,sha,HERE
from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H,N,NOISE,drift
from static_active_hodge_projection import make_grad
from static_hodge_energy_control_variate import prepare,lap
from static_phase_skew_control_variate import fit
from numpy.polynomial.legendre import leggauss
import numpy as np,json
def setup(M,pr,index=2):
 i,j,I,J,K=[pr[z]for z in ('i','j','I','J','K')]
 W=pr['W2'][:,index];T=pr['W3'][:,index];nz=W!=0;i=i[nz];j=j[nz];W=W[nz];nz=T!=0;I=I[nz];J=J[nz];K=K[nz];T=T[nz]
 ip=pr['ip'];cut=pr['cfg'][index,0];lam=pr['cfg'][index,2]
 C=1/(M.K+M.m[0]);ctr=(-M.u/6)*(np.maximum(M.K,M.K[ip])>=cut)/(lam+2*M.K+M.K[ip]+3*M.m[0])
 starts=np.r_[0,np.flatnonzero(np.diff(I))+1];unique=I[starts]
 key=np.union1d(i*M.N+j,I*M.N+J);map2=np.searchsorted(key,i*M.N+j);map3=np.searchsorted(key,I*M.N+J)
 HH=np.zeros(len(key));HH[map2]=2*W
 return dict(i=i,j=j,I=I,J=J,K=K,W=W,T=T,starts=starts,unique=unique,keyi=key//M.N,keyj=key%M.N,H0=HH,map3=map3,ip=ip,C=C,ctr=ctr,lin=pr['linear'][index])
def gaussian_square(M,Z,V,beta,Vdot,p,dirnorm=False,components=False):
 """E |eta(Z+xi)|² and simultaneous directional derivative in (Z,V).
 Complex Fourier coordinates use real-field symmetry and diagonal conjugate covariance.
 """
 i,j,I,J,K,W,T,ip=[p[z]for z in ('i','j','I','J','K','W','T','ip')]
 lc=p['lin']+3*np.dot(p['ctr'],V);ld=3*np.dot(p['ctr'],Vdot)
 mean=(Z[:,i]*Z[:,j])@W+(Z[:,I]*Z[:,J]*Z[:,K])@T+lc*Z[:,ip]
 dm=(beta[:,i]*Z[:,j]+Z[:,i]*beta[:,j])@W+(beta[:,I]*Z[:,J]*Z[:,K]+Z[:,I]*beta[:,J]*Z[:,K]+Z[:,I]*Z[:,J]*beta[:,K])@T+ld*Z[:,ip]+lc*beta[:,ip]
 grad=np.zeros_like(Z);dg=np.zeros_like(Z)
 grad[:,i]=2*W[None]*Z[:,j];dg[:,i]=2*W[None]*beta[:,j]
 a=3*T[None]*Z[:,J]*Z[:,K];da=3*T[None]*(beta[:,J]*Z[:,K]+Z[:,J]*beta[:,K])
 grad[:,p['unique']]+=np.add.reduceat(a,p['starts'],axis=1)
 dg[:,p['unique']]+=np.add.reduceat(da,p['starts'],axis=1)
 grad[:,ip]+=lc;dg[:,ip]+=ld
 H=np.broadcast_to(p['H0'][None],(len(Z),len(p['H0']))).astype(complex).copy();DH=np.zeros_like(H)
 H[:,p['map3']]+=6*T[None]*Z[:,K];DH[:,p['map3']]+=6*T[None]*beta[:,K]
 u,v=p['keyi'],p['keyj'];W2=V[u]*V[v];dW2=Vdot[u]*V[v]+V[u]*Vdot[v]
 W3=V[I]*V[J]*V[K];dW3=Vdot[I]*V[J]*V[K]+V[I]*Vdot[J]*V[K]+V[I]*V[J]*Vdot[K]
 f=abs(mean)**2+np.sum(abs(grad)**2*V[None],axis=1)+.5*np.sum(abs(H)**2*W2[None],axis=1)+6*np.sum(T*T*W3)
 df=2*(mean.conj()*dm).real+np.sum(2*(grad.conj()*dg).real*V[None]+abs(grad)**2*Vdot[None],axis=1)+.5*np.sum(2*(H.conj()*DH).real*W2[None]+abs(H)**2*dW2[None],axis=1)+6*np.sum(T*T*dW3)
 if dirnorm:
  # Exact Gaussian square of directional derivative, beta held deterministic.
  # With Vdot=0 it is degree<=2; third derivative identically zero.
  assert np.max(abs(Vdot))==0
  gparts=np.column_stack([abs(dm)**2,np.sum(abs(dg)**2*V[None],axis=1),.5*np.sum(abs(DH)**2*W2[None],axis=1)])
  gn=gparts.sum(1)
  return (f,df,gn,gparts) if components else (f,df,gn)
 return f,df
def quad(M,p,order=6):
 # Separate small diffusion times from slow neutral contraction.
 edges=np.array([0,.004,.02,.08,.3,1.,12/M.m[0]])
 nodes,w=leggauss(order);out=[]
 for band,(a,b)in enumerate(zip(edges[:-1],edges[1:])):
  for t,wt in zip(a+(nodes+1)*(b-a)/2,w*(b-a)/2):
   A=np.exp(-(M.K+M.m[0])*t);V=p['C']*(1-A*A);out.append((band,A,V,wt))
 return out
def batch(M,X,p,pr,nodes):
 b=drift(M,X);B0=-(M.K+M.m[0])*X;B=b-B0;zero=np.zeros(M.N)
 low=M.K<pr['cfg'][2,0]
 out=[]
 for band,A,V,wt in nodes:
  Z=X*A
  f,_,gn=gaussian_square(M,Z,V,B*A,zero,p,True)
  _,_,gH=gaussian_square(M,Z,V,B*A*(~low),zero,p,True)
  _,_,gL=gaussian_square(M,Z,V,B*A*low,zero,p,True)
  out.append(np.stack([f,gn,gH,gL],1))
 return np.stack(out,1)/NOISE[9]
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pr=prep(M);p=setup(M,pr);k=np.arange(M.N)-M.i0
 X=(.03*np.cos(k)+.02j*np.sin(k))[None];zero=np.zeros(M.N);b=drift(M,X)
 a,c,*_=evaluate(X,b,pr);f,_=gaussian_square(M,X,zero,np.zeros_like(X),zero,p)
 err=abs(f-abs(a[:,2]+c[:,2])**2).max();assert err<1e-12
 v,_=gaussian_square(M,np.zeros_like(X),p['C'],np.zeros_like(X),zero,p);err2=abs(v[0]-sum(pr['ref'][2,:2]));assert err2<1e-12
 # Three real Gaussian coordinates, degree 6 exact quadrature (4-point Hermite).
 V=np.zeros(M.N);i=M.idx[(1,0,0)];j=M.N-1-i;V[i]=V[j]=.02;V[M.i0]=.01
 calc,_=gaussian_square(M,X,V,np.zeros_like(X),zero,p);rn,wn=np.polynomial.hermite.hermgauss(4);dirs=[]
 for d in (1.,1j):
  q=np.zeros(M.N,complex);q[i]=d/np.sqrt(2);q[j]=q[i].conj();dirs.append(q*np.sqrt(2*V[i]))
 q=np.zeros(M.N,complex);q[M.i0]=np.sqrt(2*V[M.i0]);dirs.append(q)
 val=0.
 for ia,x in enumerate(rn):
  for ib,y in enumerate(rn):
   for ic,z in enumerate(rn):
    Z=X+x*dirs[0]+y*dirs[1]+z*dirs[2];a,c,*_=evaluate(Z,drift(M,Z),pr);val+=wn[ia]*wn[ib]*wn[ic]*abs(a[0,2]+c[0,2])**2/np.pi**1.5
 err3=abs(val-calc[0]);assert err3<1e-10
 # Directional derivative both mean and covariance.
 A=np.exp(-.01*(M.K+M.m[0]));Z=X*A;V=p['C']*(1-A*A);beta=b*A;Vd=2*A*A
 _,der=gaussian_square(M,Z,V,beta,Vd,p);eps=1e-6/max(1,np.linalg.norm(beta))
 vp=gaussian_square(M,Z+eps*beta,V+eps*Vd,np.zeros_like(beta),zero,p)[0];vm=gaussian_square(M,Z-eps*beta,V-eps*Vd,np.zeros_like(beta),zero,p)[0]
 e4=np.max(abs(der-(vp-vm)/(2*eps))/(1+abs(der)));assert e4<1e-7
 print('square Stein checks',err,err2,err3,e4,flush=True)
def run(R):
 r,h=PARAM[R];M=FieldStrang(R,r,h,H).model;pr=prep(M);p=setup(M,pr);nodes=quad(M,p,order=3);roots=[];shas=[]
 for seed in SEEDS[R]:
  src=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert sha(src)==rec['sha256'];shas.append(rec['sha256']);arr=np.load(src)['snapshots'];levels=[]
  for l in range(2):
   chains=[]
   for c in range(N):
    X=arr[l,::25,c,:];z=[batch(M,X[j:j+3],p,pr,nodes)for j in range(0,len(X),3)]
    chains.append(np.concatenate(z).mean(0))
   levels.append(chains)
  roots.append(levels)
 x=np.array(roots);x=x.transpose(1,0,2,3,4).reshape(2,2*N,len(nodes),4)
 w=np.array([v[3]for v in nodes]);band=np.array([v[0]for v in nodes]);ref=pr['ref'][2,:2].sum()/NOISE[9]
 def summ(a):
  J=np.sqrt(np.maximum(a[...,1:],0))*w[:,None]
  js=J.sum(0);bb=np.array([J[band==i].sum(0)for i in range(6)])
  ratios=(js+np.sqrt(js**2+ref))**2/ref
  return np.r_[js,ratios,bb.ravel()]
 a=x.mean(1);out=np.array([summ(v)for v in a]);jk=np.array([[summ(np.delete(x[l],j,axis=0).mean(0))for l in range(2)]for j in range(2*N)])
 se=np.sqrt((len(jk)-1)/len(jk)*((jk-jk.mean(0))**2).sum(0))
 d=dict(scope='positive directional Stein comparison integrand; actual static snapshot subset, quadrature/tail not certified; no new acquisition',R=R,kappa=M.kap,raw_sha256=shas,physical_cut=18,lambda_engineering=pr['cfg'][2,2],snapshot_stride=25,reference_white=ref,columns=['J_total','J_high','J_low','ratio_total','ratio_high_only_not_full','ratio_low_only_not_full',*[f'band{i}_{s}'for i in range(6)for s in ('total','high','low')]],point=out.tolist(),chain_jackknife_SE=se.tolist(),node_means=a.tolist(),weights=w.tolist(),bands=band.tolist())
 (HERE/f'R{R}_static_wick_directional_stein.json').write_text(json.dumps(d,indent=2)+'\n')
 print(R,'fine J',out[1,:6].tolist(),'SE',se[1,:6].tolist(),flush=True)
if __name__=='__main__':
 check()
 for R in PARAM:run(R)
