"""Central-state path sign interaction with marginal reject atoms.
Checks algebra with a frozen T4 cubic reference and deterministic path states."""
import numpy as np
from mh_local_affine_check import state,model,wave,idx,h
from mh_t4_static_sign_witness import records,I,J,L,K,q,zero
A,T=records[48]
C=A-3*sum(T[k]/q[i] for k,(i,j,l) in enumerate(zip(I,J,L)) if l==zero)
def u(x):return (C*x[zero]+np.sum(T*x[I]*x[J]*x[L])).real
def grad_u(x):
 # gradient output at minus differentiated wave, real Parseval conjugate
 v=np.bincount(I,weights=(3*T*x[J]*x[L]).real,minlength=len(x))+1j*np.bincount(I,weights=(3*T*x[J]*x[L]).imag,minlength=len(x))
 v[zero]+=C
 return v.conj()
def dot(a,b):return np.vdot(a,b).real
for amp in (.8,2.,4.):
 X=np.array([state(amp*(1+.07*np.sin(i/3)),.3+.06*i)for i in range(17)])
 X[4]=X[3];X[11]=X[10]
 m=np.array([model(x)[1:]for x in X]);G=m[:,0,:];f=m[:,1,:]
 # Actual proposal sign scores; self loops cancel between directions exactly,
 # independent of the unknown sign-specific marginal rejection rates.
 mf=mb=0.;trap=curr=defect=0.
 for j,(x,y) in enumerate(zip(X[:-1],X[1:])):
  if np.array_equal(x,y):continue
  delta=y-x
  mf+=.5*dot(f[j],delta+h*G[j]);mb+=.5*dot(f[j+1],-delta+h*G[j+1])
  trap+=.5*dot(f[j]+f[j+1],delta)
  Vx=f[j]-grad_u(x);Vy=f[j+1]-grad_u(y)
  curr+=.5*dot(Vx+Vy,delta)
  defect+=.5*np.sum(T*delta[I]*delta[J]*delta[L]).real
 D=mf-mb
 hh=h/2*(dot(f[0],G[0])-dot(f[-1],G[-1]))
 assert abs(D-trap-hh)<1e-12
 assert abs(trap-(u(X[-1])-u(X[0])+curr+defect))<1e-12
 print('true R3 deterministic algebra',amp,'raw sign difference',D,'T4 endpoint diff',u(X[-1])-u(X[0]),'current',curr,'cubic defect',defect,'MH boundary',hh)
