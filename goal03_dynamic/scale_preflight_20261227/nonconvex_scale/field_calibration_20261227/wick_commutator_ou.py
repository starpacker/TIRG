"""Exact Gaussian mean of polynomial (L-L0)eta with covariance derivative.
Reference algebra only, never assumes actual active law Gaussian.
"""
from static_wick_high_corrector import prep,evaluate
from static_drift_moment_diagnostic import FieldStrang,PARAM,H,drift
from scipy.fft import fftn
from numpy.polynomial.legendre import leggauss
import numpy as np
def precompute(M,pr,index=2,order=6,extent=6.):
 p=np.array([1,0,0]);K=M.K;C=1/(K+M.m[0]);cut,_,lam,_=pr['cfg'][index]
 W2=pr['W2'][:,index];W3=pr['W3'][:,index];i,j,I,J,Kk=[pr[z]for z in ('i','j','I','J','K')]
 nz2=W2!=0;nz3=W3!=0;i=i[nz2];j=j[nz2];W2=W2[nz2];I=I[nz3];J=J[nz3];Kk=Kk[nz3];W3=W3[nz3]
 part=p-M.keys;pos=part%M.P;idx=np.array([M.idx.get(tuple(z),-1)for z in part]);ip=pr['ip']
 contraction=(-M.u/6)*(np.maximum(K,K[ip])>=cut)/(lam+2*K+K[ip]+3*M.m[0])
 nodes,w=leggauss(order);tmax=extent/(lam+cut);ts=(nodes+1)*tmax/2;ws=w*tmax/2*np.exp(-lam*ts)
 cfg=[]
 def sums(V,Vdot):
  # Covariance dependence of the exact Stein contractions
  AV=np.bincount(J,weights=W3*V[Kk],minlength=M.N);Ad=np.bincount(J,weights=W3*Vdot[Kk],minlength=M.N)
  gg=18*M.g*np.sum(part[J]*M.keys[Kk],axis=1)
  BV=np.bincount(J,weights=W3*V[Kk]*gg,minlength=M.N);Bd=np.bincount(J,weights=W3*Vdot[Kk]*gg,minlength=M.N)
  g2=18*M.g*(M.keys[j]@p)
  aq=np.sum(W2*V[j]);aqd=np.sum(W2*Vdot[j]);bq=np.sum(W2*V[j]*g2);bqd=np.sum(W2*Vdot[j]*g2)
  h3=np.sum(W3*V[J]*V[Kk]);h3d=np.sum(W3*(Vdot[J]*V[Kk]+V[J]*Vdot[Kk]))
  Lc=pr['linear'][index]+3*np.sum(contraction*V);Lcd=3*np.sum(contraction*Vdot)
  return V.sum(),Vdot.sum(),V@K,Vdot@K,AV,Ad,BV,Bd,aq,aqd,bq,bqd,h3,h3d,Lc,Lcd
 for t,w in zip(ts,ws):
  A=np.exp(-(K+M.m[0])*t);V=C*(1-A*A);Vdot=2*A*A;low=K<cut
  cfg.append((A,V,Vdot,low,w,sums(V,Vdot),sums(V*low+C*(~low),Vdot*low)))
 return dict(I=I,J=J,K=Kk,i=i,j=j,W2=W2,W3=W3,part=part,pos=pos,idx=idx,ip=ip,cfg=cfg,cut=cut,lam=lam,calc_sums=sums,linear=pr['linear'][index])
def avg_comm(M,Z,beta,pre,stats):
 V,Vd,KV,KVd,AV,Ad,BV,Bd,aq,aqd,bq,bqd,h3,h3d,Lc,Lcd=stats
 K=M.K;Y=M.field(Z);KY=M.field(Z*K);B=M.field(beta);KB=M.field(beta*K)
 sqfull=fftn(Y*Y,axes=(-3,-2,-1))/M.P**3;sd=2*fftn(Y*B,axes=(-3,-2,-1))/M.P**3
 sq=M.modes(Y*Y);cube=M.modes(Y**3);c=M.m[0]-M.rs[0]-M.u/2*V;cd=-M.u/2*Vd
 BB=c*Z+M.g*(M.modes(Y*KY)-.5*K*sq)-M.u/6*cube
 BB[:,M.i0]+=M.hs[0]+M.g*KV
 Bd=c*beta+cd*Z+M.g*(M.modes(B*KY+Y*KB)-K*M.modes(Y*B))-M.u/2*M.modes(Y*Y*B)
 Bd[:,M.i0]+=M.g*KVd
 i,j,I,J,Kk,W2,W3=[pre[z]for z in ('i','j','I','J','K','W2','W3')]
 ip=pre['ip'];Zp=Z[:,ip];bp=beta[:,ip];pos=pre['pos'];qq=pre['part'];ids=pre['idx']
 # Main averaged derivative times averaged drift.
 val=2*(BB[:,i]*Z[:,j])@W2+3*(BB[:,I]*Z[:,J]*Z[:,Kk])@W3+Lc*BB[:,ip]
 der=2*(Bd[:,i]*Z[:,j]+BB[:,i]*beta[:,j])@W2+3*(Bd[:,I]*Z[:,J]*Z[:,Kk]+BB[:,I]*beta[:,J]*Z[:,Kk]+BB[:,I]*Z[:,J]*beta[:,Kk])@W3+Lcd*BB[:,ip]+Lc*Bd[:,ip]
 # Gaussian Stein quadratic derivative contraction.
 sp=sqfull[:,*(M.keys[ip]%M.P)];sdp=sd[:,*(M.keys[ip]%M.P)]
 val+=-M.u*aq*sp+2*bq*Zp
 der+=-M.u*(aqd*sp+aq*sdp)+2*(bqd*Zp+bq*bp)
 # Gaussian Stein cubic first derivative contraction, grouped on remaining j.
 zz=np.zeros_like(Z);bd=np.zeros_like(beta);ok=ids>=0;zz[:,ok]=Z[:,ids[ok]];bd[:,ok]=beta[:,ids[ok]]
 sqj=sqfull[:,pos[:,0],pos[:,1],pos[:,2]];dsj=sd[:,pos[:,0],pos[:,1],pos[:,2]]
 delta=np.all(qq==0,axis=1);J0=c*delta[None]-M.u/2*sqj;Jd=cd*delta[None]-M.u/2*dsj
 S=AV[None]*J0+BV[None]*zz
 # BB directional derivative variable Bd was reused; covariance Bdot is named Bvc below.
 # Retain covariance derivative from stats directly.
 Bvc=stats[7]
 DS=Ad[None]*J0+AV[None]*Jd+Bvc[None]*zz+BV[None]*bd
 val+=6*np.sum(Z*S,1);der+=6*np.sum(beta*S+Z*DS,1)
 # Gaussian Stein second derivative contraction, p != 0.
 val-=3*M.u*Zp*h3;der-=3*M.u*(bp*h3+Zp*h3d)
 return val,der
def second_corrector(M,X,b,pre):
 eta=np.zeros(len(X),complex);Le=np.zeros_like(eta)
 for A,V,Vdot,low,w,st,sl in pre['cfg']:
  Z=X*A;beta=b*A;f,l=avg_comm(M,Z,beta,pre,st);fl,ll=avg_comm(M,Z*low,beta*low,pre,sl)
  eta+=w*(f-fl);Le+=w*(l-ll)
 return eta,Le
def check():
 r,h=PARAM[3];M=FieldStrang(3,r,h,H).model;pr=prep(M);p=precompute(M,pr);k=np.arange(M.N)-M.i0
 X=(.03*np.cos(k)+.02j*np.sin(k))[None];b=drift(M,X)
 eta2,eta3,Le2,Le3,F2,F3=evaluate(X,b,pr);C=(Le2+Le3-pr['cfg'][:,2]*(eta2+eta3)+F2+F3)[:,2]
 st=p['calc_sums'](np.zeros(M.N),np.zeros(M.N));z,l=avg_comm(M,X,b,p,st)
 err=np.max(abs(z-C)/(1+abs(C)));print('commutator zero covariance exact',err,flush=True);assert err<1e-10
 # Exact Gaussian cubature on three real modes (degree <=5).
 V=np.zeros(M.N);i=M.idx[(1,0,0)];j=M.N-1-i;V[M.i0]=.01;V[i]=V[j]=.02
 st=p['calc_sums'](V,np.zeros(M.N));val,_=avg_comm(M,X,np.zeros_like(b),p,st)
 rn,wn=np.polynomial.hermite.hermgauss(3);directions=[]
 for a in [1.,1j]:
  q=np.zeros(M.N,complex);q[i]=a/np.sqrt(2);q[j]=q[i].conj();directions.append(q*np.sqrt(2*V[i]))
 q=np.zeros(M.N,complex);q[M.i0]=np.sqrt(2*V[M.i0]);directions.append(q)
 vals=0j
 for ia,x in enumerate(rn):
  for ib,y in enumerate(rn):
   for ic,z in enumerate(rn):
    Z=X+x*directions[0]+y*directions[1]+z*directions[2];B=drift(M,Z);a,c,la,lc,f2,f3=evaluate(Z,B,pr)
    v=(la+lc-pr['cfg'][:,2]*(a+c)+f2+f3)[0,2]
    vals+=wn[ia]*wn[ib]*wn[ic]*v/np.pi**1.5
 err2=abs(vals-val[0])/(1+abs(vals));print('Gaussian 3-coordinate cubature exact',err2,flush=True);assert err2<1e-9
 # Actual L of finite second corrector checked by finite difference at a true field.
 ex,L=second_corrector(M,X,b,p);lap=np.zeros_like(ex);dirs=[np.eye(M.N,dtype=complex)[M.i0]]
 for k in range(M.i0+1,M.N):
  j=M.N-1-k
  for a in (1.,1j):
   q=np.zeros(M.N,complex);q[k]=a/np.sqrt(2);q[j]=q[k].conj();dirs.append(q)
 def value(Z):return second_corrector(M,Z,np.zeros_like(Z),p)[0]
 eps=1e-4
 for q in dirs:lap+=(value(X+eps*q)-2*ex+value(X-eps*q))/eps**2
 t=1e-6/max(1,np.linalg.norm(b));d=(value(X+t*b)-value(X-t*b))/(2*t)
 err3=np.max(abs(L-lap-d)/(1+abs(L)));print('second corrector true L check',err3,flush=True);assert err3<1e-5
if __name__=='__main__':check()
