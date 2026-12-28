"""Conditional bbar certified centering reduction, static QMC diagnostic.
No physical data, no time-arrow, no confirmation; calibrated even passive Gibbs.
Exact A_y control identity for polynomial shell energies.
"""
import numpy as np, json
from fractions import Fraction as Fr
from pathlib import Path
from passive_conditional_high_dual_qmc import FieldStrang,PARAM,H,proposal,logsumexp,ROOTS
from scipy.linalg import solve
HERE=Path(__file__).parent

def calc(M,X):
 x=X[:,M.i0].real;t=x*x;r=float(M.rs[0]);k=M.K
 F=M.field(X);G=(M.K+r)*X+M.u/6*M.modes(F**3)
 # independent real Fourier degrees (sum over conjugate modes equals real sum).
 ks=sorted(set(k[k>0]));E=np.stack([np.sum(abs(X[:,k==s])**2,axis=1)for s in ks],1)
 A=np.stack([2*np.sum((X[:,k==s].conj()*G[:,k==s]).real,axis=1)-2*np.sum(k==s)for s in ks],1)
 beta=M.g*(E@np.array(ks))
 # An independent directly computed zero-mode active term.
 F0=M.field(X*k);bcheck=M.g*np.mean(F*F0,axis=(-3,-2,-1))
 assert np.max(abs(beta-bcheck))<1e-10
 return t,E,A,beta,ks

def base(M,t,E,A,beta,ks,B0,B1,option):
 # w(t): globally polynomial in x²; conditional controls only, x is fixed under A_y.
 w=np.stack([np.ones_like(t),t,t*t],axis=1)
 # scaled t for conditioning; generator does not differentiate x.
 A0=np.column_stack((A,A*t[:,None]))
 names=[f'A_energy_K{s:g}'for s in ks]+[f'x2*A_energy_K{s:g}'for s in ks]
 if option=='coarse_products':
  cut=[45,90,135,180,270,1e9];gg=[];ag=[];lo=0
  for hi in cut:
   inds=[i for i,k in enumerate(ks)if lo<k<=hi]
   if inds:gg.append(E[:,inds].sum(1));ag.append(A[:,inds].sum(1))
   lo=hi
  prod=[];pn=[]
  for i,ei in enumerate(gg):
   for j in range(i,len(gg)):
    ej=gg[j];ai=ag[i];aj=ag[j]
    prod.append(ei*aj+ej*ai-(8*ei if i==j else 0));pn.append(f'A_coarse_E{i}E{j}')
  A0=np.column_stack((A0,np.array(prod).T));names+=pn
 if option=='virial':
  A0=np.sum(A,axis=1)[:,None];names=['A_total_energy']
 return w,A0,np.maximum(B0+B1*t,0),names

def fit(B,Q,target,weights,reg):
 X=np.column_stack((B,Q));sd=np.sqrt(weights@(X*X));assert np.min(sd)>0
 Z=X/sd;M=Z.T@(weights[:,None]*Z)
 # regularization only to choose trial avoid singularity; any trial valid mathematically.
 P=np.eye(len(sd))*reg;P[:B.shape[1],:B.shape[1]]*=.01
 co=solve(M+P,Z.T@(weights*target),assume_a='pos')/sd
 return co

def main(R):
 M=FieldStrang(R,PARAM[R][0],0,H).model
 ex=json.loads((HERE/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['exact'];B0=float(Fr(ex['cross_B0']));B1=float(Fr(ex['cross_B1']))
 roots=[]
 for root in ROOTS:
  X,lw,_=proposal(M,9,root);p=np.exp(lw-logsumexp(lw));panels=[calc(M,X[i:i+16])for i in range(0,len(X),16)]
  t,E,A,beta=[np.concatenate([p[j]for p in panels])for j in range(4)]
  roots.append((t,E,A,beta,panels[0][4],p))
 rows=[]
 for held in range(2):
  T,E,A,beta,ks,p=roots[1-held];Th,Eh,Ah,bh,ksh,ph=roots[held];assert ks==ksh
  for cfg in ('virial','energy','coarse_products'):
   w,Q,B,name=base(M,T,E,A,beta,ks,B0,B1,cfg);wh,Qh,Bh,_=base(M,Th,Eh,Ah,bh,ks,B0,B1,cfg)
   for reg in (1e-6,1e-4,1e-3):
    co=fit(w,Q,beta,p*B,reg);pred=wh@co[:3];cv=Qh@co[3:];raw=bh-pred;rem=raw-cv
    # true conditional Jensen bound is exact with rigorously integrated residual square.
    # displayed population integral is not rigorous; conditional bbar comparison is separate spline only.
    j=json.loads((HERE/f'R{R}_passive_conditional_high_dual_qmc.json').read_text())['conditional_grids'][1-held]
    from scipy.interpolate import CubicHermiteSpline
    g=np.array(j['grid']);m=np.array(j['mean']);d=np.array(j['derivative'])
    spline=CubicHermiteSpline(np.r_[-g[:0:-1],g],np.r_[m[:0:-1],m],np.r_[-d[:0:-1],d])
    approx=spline(np.sqrt(Th));row=dict(held=held,config=cfg,reg=reg,B0=B0,B1=B1,conditional_center_bound_display=float(np.sqrt(ph@(Bh*rem*rem))),no_control_display=float(np.sqrt(ph@(Bh*raw*raw))),spline_difference_display=float(np.sqrt(ph@(Bh*(approx-pred)**2))),w_coeff=co[:3].tolist(),control_names=name,control_coeff=co[3:].tolist())
    rows.append(row)
   # fixed unregularized exact virial coefficient g/2, w fit only (no fit in psi)
  w,Q,B,name=base(M,T,E,A,beta,ks,B0,B1,'virial');wh,Qh,Bh,_=base(M,Th,Eh,Ah,bh,ks,B0,B1,'virial')
  co=fit(w,Q[:,:0],beta-M.g/2*Q[:,0],p*B,1e-8);rem=bh-wh@co-M.g/2*Qh[:,0]
  rows.append(dict(held=held,config='exact_virial_coeff',conditional_center_bound_display=float(np.sqrt(ph@(Bh*rem*rem))),w_coeff=co.tolist(),control_coeff=[M.g/2]))
  print(R,held,[(j['config'],j.get('reg'),round(j['conditional_center_bound_display'],5))for j in rows if j['held']==held],flush=True)
 out=dict(R=R,scope='actual known passive Gibbs mathematical QMC cross-fit, conditional centering control Jensen exact, displayed integrals not rigorous',roots=rows)
 (HERE/f'R{R}_PASSIVE_CONDITIONAL_BBAR_CONTROL.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
 for R in (3,4,5):main(R)
