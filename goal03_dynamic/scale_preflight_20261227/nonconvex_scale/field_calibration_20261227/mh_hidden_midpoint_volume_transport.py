"""Volume preserving pairwise hidden active flows, midpoint anchored.
Original true kernel deterministic algebra check only."""
import numpy as np
from mh_all_hidden_nonlinear_transport import W,KW,K,idx,h,cameras,f,compact,state,model
zero=idx[(0,0,0)]
conv={}
for k in W:
 I=[];J=[];C=[]
 for i in W:
  j=tuple(a-b for a,b in zip(k,i))
  if j in idx:
   I.append(idx[i]);J.append(idx[j]);C.append(.01*(KW[i]+KW[j]-KW[k]))
 conv[k]=(np.array(I),np.array(J),np.array(C))
def force_k(x,k):
 I,J,C=conv[k];return np.sum(C*x[I]*x[J])
def clip(z,m):
 return z*min(1.,m/max(abs(z),1e-300))
def subflow(x,k,t):
 x=x.copy()
 if k==(0,0,0):
    x[zero]+=t*clip(force_k(x,k).real,64.);return x
 i=idx[k];nk=tuple(-a for a in k);j=idx[nk]
 z=x[i];x[i]=x[j]=0
 b=clip(force_k(x,k),64.)
 k2=tuple(2*a for a in k)
 a=clip(.02*(KW[nk]+KW[k2]-KW[k])*x[idx[k2]],64.) if k2 in idx else 0j
 # force z'=b+a conjugate(z), trace-zero real plane,
 # coefficients unchanged over same pair subflow.
 s=abs(a)
 if s<1e-14:
    z+=t*b
 else:
    v=t*s;co=np.cosh(v);sh=np.sinh(v)/s
    m2=2*np.sinh(v/2)**2/(s*s)
    z=co*z+sh*a*z.conjugate()+sh*b+m2*a*b.conjugate()
 x[i]=z;x[j]=z.conjugate();return x
def flow(x,mask,t):
 ks=[(0,0,0)]+[k for k,m in zip(W,mask) if m and k>tuple(-a for a in k)]
 # Palindromic Strang, each affine pair flow has determinant1, inverse by -t.
 for k in ks:x=subflow(x,k,t/2)
 for k in reversed(ks):x=subflow(x,k,t/2)
 return x
def map_forward(X,mask):
 X,wh=compact(X);a=wh[8];c=np.zeros_like(X)
 for i in range(a,len(X)-1):c[i+1]=c[i]+flow(X[i],mask,h)-X[i]
 for i in range(a-1,-1,-1):c[i]=c[i+1]-flow(X[i],mask,h)+X[i]
 return (X-c)[wh],c[wh]
def inverse(Z,mask):
 Z,wh=compact(Z);a=wh[8];c=np.zeros_like(Z);X=Z.copy()
 for i in range(a,len(Z)-1):
    c[i+1]=c[i]+flow(X[i],mask,h)-X[i]
    X[i+1]=Z[i+1]+c[i+1]
 for i in range(a-1,-1,-1):
    X[i]=flow(Z[i]+c[i+1],mask,-h)
    c[i]=X[i]-Z[i]
 return X[wh],c[wh]
def check(label,amp):
 mask=cameras(label)
 X=np.array([state(amp*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(17)])
 X[4]=X[3];X[11]=X[10]
 Z,c=map_forward(X,mask);P,pc=inverse(Z,mask)
 Q,qc=inverse(Z[::-1],mask);Q=Q[::-1];qc=qc[::-1]
 ZQ,_=map_forward(Q[::-1],mask)
 assert np.max(abs(P-X))<2e-11 and np.max(abs(ZQ[::-1]-Z))<2e-11
 assert np.array_equal(X[:,~mask],Q[:,~mask])
 err=0.;force=0.
 for x in np.r_[X,Q]:
    F=mask*f(x);dX=flow(x,mask,h)-x
    force=max(force,np.linalg.norm(F));err=max(err,np.linalg.norm(dX-h*F))
 print(label,amp,'max shift',max(np.max(np.linalg.norm(c,axis=1)),np.max(np.linalg.norm(qc,axis=1))),
    'max force',force,'max local force residual in proposal',err,'both volume determinants exactly1')
if __name__=='__main__':
 for label in ('A','B'):
    for amp in (4.,16.,28.):check(label,amp)
