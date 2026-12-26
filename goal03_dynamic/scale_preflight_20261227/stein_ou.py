"""Deterministic Gaussian calibration of a finite-drive conditional Stein certificate.
Not the original interacting physical model, not a 3D result.
"""
import numpy as np, scipy.linalg as la, json
from math import factorial
from pathlib import Path
# five times, 4 coordinates, 2 independent 2d rotational OU modes
h=.3; times=np.arange(5)*h; rates=(1.,1.7); noise=.1
def movie(g):
 n=20; c=np.zeros((n,n))
 for i,t in enumerate(times):
  for j,s in enumerate(times):
   d=t-s
   for k,(a,om) in enumerate(zip(rates,(g,g*g))):
    ang=om*d
    R=np.array([[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]])
    c[4*i+2*k:4*i+2*k+2,4*j+2*k:4*j+2*k+2]=np.exp(-a*abs(d))*R/a
 return c
def moments(B,c,S,N):
 # For Q=w^T B w+c, Gaussian cumulants by symmetric whitening.
 L=la.cholesky(S,lower=True); eig=la.eigvalsh(L.T@B@L)
 k=[0.]+[2**(i-1)*factorial(i-1)*np.sum(eig**i)+(c if i==1 else 0.)for i in range(1,N+1)]
 m=[1.]
 from math import comb
 for i in range(1,N+1):m.append(sum(comb(i-1,j-1)*k[j]*m[i-j]for j in range(1,i+1)))
 return m
def mixmom(B,c,S,T,n):return (moments(B,c,S,n)[n]+moments(B,c,T,n)[n])/2
def one(g,cam):
 # camera A views weaker g² mode, B stronger g mode. Same two-channel noise and five frames.
 inds=[4*i+2*cam+j for i in range(5)for j in range(2)]
 O=np.zeros((10,30));O[np.arange(10),inds]=1;O[:,20:]=np.eye(10)
 rev=np.arange(20).reshape(5,4)[::-1].ravel()
 F=movie(g);G=F[np.ix_(rev,rev)]
 C0=la.block_diag(movie(0),noise**2*np.eye(10)); P=la.block_diag(F,noise**2*np.eye(10));Q=la.block_diag(G,noise**2*np.eye(10))
 L=la.cholesky(C0,lower=True);R=la.solve_triangular(L,np.eye(30),lower=True)
 U=la.qr((O@L).T,mode='full')[0]
 S=U.T@R@P@R.T@U;T=U.T@R@Q@R.T@U
 Sp=la.inv(S);Tp=la.inv(T);B=(Tp-Sp)/4
 c=(np.linalg.slogdet(T)[1]-np.linalg.slogdet(S)[1])/4
 # reference conditional projection, and hidden Gaussian Stein field
 k=10;Phi=np.zeros_like(B);Phi[:k,:k]=B[:k,:k];cc=c+np.trace(B[k:,k:])
 V=np.zeros_like(B);V[k:,:k]=-2*B[k:,:k];V[k:,k:]=-B[k:,k:]
 D=np.eye(30)-(Sp+Tp)/2;E=(Tp-Sp)/2
 sym=lambda X:(X+X.T)/2
 FD=sym(V.T@D);FE=sym(V.T@E)
 # True mixture score: - (Sp+Tp)w/2 + tanh(u)(Tp-Sp)w/2
 pp=np.sqrt(max(0,mixmom(Phi,cc,S,T,2)))
 v1=np.sqrt(max(0,mixmom(B,c,S,T,6)))/3
 v2=np.sqrt(max(0,mixmom(FD,0,S,T,2)))
 v3=(max(0,mixmom(B,c,S,T,4))*max(0,mixmom(FE,0,S,T,4)))**.25
 err=v1+v2+v3
 # Independent exact marginal KL and analytic marginal excess fee.
 Pm=O@P@O.T;Qm=O@Q@O.T
 I=.5*(np.trace(la.solve(Qm,Pm))-10+np.linalg.slogdet(Qm)[1]-np.linalg.slogdet(Pm)[1])
 BC=(la.inv(Qm)-la.inv(Pm))/4;C=(np.linalg.slogdet(Qm)[1]-np.linalg.slogdet(Pm)[1])/4
 tail=2/3*mixmom(BC,C,Pm,Qm,4)
 lo=2*max(0,pp-err)**2;hi=2*(pp+err)**2+tail
 lowerJ=max(0.,np.trace(Phi@(S-T))-pp**2)
 qlo=2*lowerJ;qhi=2*(lowerJ+err**2)+tail
 assert qlo<=I+2e-13 and I<=qhi+2e-13
 # Gaussian per-arm covariance arithmetic is ordinary floating point; comparisons with broad tolerance.
 assert lo<=I+2e-13 and I<=hi+2e-13,(g,cam,lo,I,hi)
 return dict(g=g,camera='A' if cam==1 else 'B',exact_KL=I,projected_phi_norm=pp,residual_bound=err,
    residual_parts=[v1,v2,v3],KL_interval=[lo,hi],ratio=hi/lo if lo else None,tail_fee=tail,quadratic_interval=[qlo,qhi],quadratic_ratio=qhi/qlo if qlo else None)
rows=[one(g,cam)for g in [.2,.1,.05,.02,.01,.005,.002]for cam in [1,0]]
for r in rows:print(r['g'],r['camera'],'I',f"{r['exact_KL']:.6g}",'relative residual',f"{r['residual_bound']/r['projected_phi_norm']:.5g}",'width factor',r['ratio'],'quadratic width',r['quadratic_ratio'])
Path('stein_ou.json').write_text(json.dumps({'scope':'deterministic Gaussian OU calibration, ordinary floating point; no physical gate','rows':rows},indent=2)+'\n')
