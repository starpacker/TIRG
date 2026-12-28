"""Compact exact-form physical Fourier Hodge flux Y for R5.
Common δ=-div_mu. a'=δ Y, Y_0=Q r_b (polynomial r_b upper surrogate).
No physical acqusitions. Formula uses declared r,u,m and frozen q,w coefficients."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
PTH=Path(__file__).resolve().parent;BASE=PTH.parent.parent
sys.path.insert(0,str(BASE))
from static_drift_moment_diagnostic import FieldStrang,PARAM,H
from static_active_triad_hodge import setup,get
from passive_conditional_bbar_control import calc
from passive_conditional_high_dual_qmc import proposal,ROOTS,logsumexp,drift,decompose
R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;m=float(M.m[0]);K=M.K;lam=K+m;g=M.g;u=M.u;zero=M.i0
ip,iq,il=setup(M)[:3];ok=(ip!=zero)&(iq!=zero)&(il!=zero);p,q,l=[z[ok]for z in (ip,iq,il)]
starts=np.r_[0,np.flatnonzero(np.diff(p))+1];ids=p[starts];assert len(ids)==M.N-1
# Gaussian solenoidal 2-form coefficients independent of symmetric cubic
# dual χ̂, since gradient contributions cancel from B_ij.
coef=2*g*(K[q]-K[p])/(lam[p]+lam[q]+lam[l])
ks=sorted(set(K[K>0]));kix={int(k):i for i,k in enumerate(ks)};kidx=np.array([kix.get(int(k),-1)for k in K])
rows=[r for r in json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots']if r['config']=='energy'and r['reg']==.0001];rows=sorted(rows,key=lambda z:z['held']);assert len(rows)==2
def high_form(X,V):
 # B action on high vector V in physical Fourier convention.
 Z=np.zeros_like(X);Z[:,ids]=np.add.reduceat(V[:,q]*X[:,l]*coef[None,:],starts,axis=1);return Z
def evaluate_a_flux(X,P,held):
 X=np.asarray(X);P=np.asarray(P);assert X.shape==P.shape and X.shape[-1]==M.N
 x=X[:,zero].real;U0=-P[:,zero].real
 dg=P+lam*X;dg[:,zero]=0.
 Fh=high_form(X,dg)
 cc=np.asarray(rows[held]['control_coeff']);w=np.asarray(rows[held]['w_coeff']);a=cc[:len(ks)];b=cc[len(ks):]
 c=a[kidx].copy();d=b[kidx].copy();c[zero]=d[zero]=0.
 gradq=2*(c[None,:]+d[None,:]*x[:,None]**2)*X
 mixed=U0[:,None]*gradq-4*x[:,None]*d[None,:]*X;mixed[:,zero]=0.
 # Same fixed energy conditional control, directly computed using true P.
 # A_y E_K = -2 Re Σ_{mode K} X* P - 2 multiplicity.
 t=x*x;E=np.stack([np.sum(abs(X[:,K==k])**2,axis=1)for k in ks],1)
 A=np.stack([-2*np.sum((X[:,K==k].conj()*P[:,K==k]).real,axis=1)-2*np.sum(K==k)for k in ks],1)
 blo=g*(E@np.asarray(ks));qval=A@a+t*(A@b);rb=blo-qval-(w[0]+w[1]*t+w[2]*t*t)
 Y=Fh+mixed;Y[:,zero]=rb
 assert np.max(abs(Y-Y[:,::-1].conj()))<1e-9
 return Y,Fh,mixed,rb
if __name__=='__main__':
 # Export compact generating polynomial and exact input hashes.
 from fractions import Fraction as F
 src=dict(scope='compact exact-form polynomial Y generator, physical Fourier indices order of actual W; zero component r_b gives PSD Gram upper, exact offdiag with conditional centered b flux; all coefficients from fixed actual protocol',
   mass=str(F(float(m))),r=str(F(str(PARAM[5][0]))),u=str(F(5,3)),g_binary=str(F(float(g))),g_physical_sqrt='(1/50)*sqrt(3/5)',
   high_formula='sum q+l=p all nonzero: 2*g*(Kq-Kp)/(Kp+Kq+Kl+3*m)*(Pq+(Kq+m)*Xq)*Xl',
   mixed_formula='(-P0)*2*(c_K+d_K*x²)*Xp - 4*d_K*x*Xp',
   low_formula='beta0 - sum_K[(c_K+d_K*x²)*(-2 Re sumK conj(X) P - 2 N_K)] - w0 - w1*x² - w2*x⁴',
   modes=[list(map(int,p))for p in M.keys],K=list(map(int,K)),shells=list(map(int,ks)),
   roots=[dict(held=z['held'],c=[str(F(float(c)))for c in z['control_coeff'][:len(ks)]],d=[str(F(float(c)))for c in z['control_coeff'][len(ks):]],w=[str(F(float(c)))for c in z['w_coeff']])for z in rows],
   source_sha256=hashlib.sha256((BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json').read_bytes()).hexdigest())
 (PTH/'A_HODGE_FLUX_COMPACT.json').write_text(json.dumps(src,indent=2)+'\n')
