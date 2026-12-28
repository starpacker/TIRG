"""Exact-form Gaussian vector norm by charge sum, floating preflight."""
import json,math,time,itertools
import numpy as np
from scipy.signal import fftconvolve
from a_hodge_vector_evaluate import *
W=np.asarray([z for z in M.keys if tuple(z)!=(0,0,0)],int);N=len(W);kk=9*np.sum(W*W,axis=1);ss=1/(kk+m);sx=1/m;S=ss.sum();ell=m-float(M.rs[0])-u*S/2
idx={tuple(k):i for i,k in enumerate(W)};qidx=np.array([[idx.get(tuple(p-l),-1)for l in W]for p in W]);A=np.zeros((N,N));ok=qidx>=0
A[ok]=2*g*(kk[qidx[ok]]-np.broadcast_to(kk[:,None],A.shape)[ok])/(kk[qidx[ok]]+np.broadcast_to(kk[:,None],A.shape)[ok]+np.broadcast_to(kk[None,:],A.shape)[ok]+3*m)
Cs=A@ss;Ip=np.eye(N);S1=np.zeros((11,)*3);S1[tuple((W+5).T)]=ss;S2=fftconvolve(S1,S1);S3=fftconvolve(S2,S1);conv={1:S1,2:S2,3:S3};psum=W[:,None,:]+W[None,:,:]
def lookup(T,z):
 rad=(T.shape[0]-1)//2;v=z+rad;ok=np.all((v>=0)&(v<=2*rad),axis=-1);out=np.zeros(ok.shape);out[ok]=T[tuple(v[ok].T)];return out
def make_coeff(held):
 rr=rows[held];cc=np.asarray(rr['control_coeff']);ix={int(k):i for i,k in enumerate(ks)};c=np.array([cc[ix[k]]for k in kk]);d=np.array([cc[len(ks)+ix[k]]for k in kk])
 # Normal-ordered high1 and Gaussian x Wick H1,H3,H5.
 B1=-u*Cs+2*c*(float(M.rs[0])+u*S/2+u*ss)-4*d
 B3=u*c/3+2*d*(float(M.rs[0])+u*S/2+u*ss)
 B5=u*d/3
 H1={1:B1+3*sx*B3+15*sx*sx*B5,3:B3+10*sx*B5,5:B5}
 # High2 ordered kernel A_sym on q+l=p.
 Asym=np.zeros_like(A)
 I,J=np.nonzero(ok);Asym[I,J]=(A[I,J]+A[I,qidx[I,J]])/2
 B0=ell*Asym-u*Cs[:,None]/2+u*c[:,None]*ss[:,None];B2=-u*Asym/2+u*d[:,None]*ss[:,None]
 H2={0:(B0+sx*B2)*ok,2:B2*ok}
 # High3,4 singled kernel.
 D1=-u/2*A+u*c[:,None]*Ip;D3=u*d[:,None]*Ip
 H3={1:D1+3*sx*D3,3:D3}
 D0=-u/6*A+u/3*c[:,None]*Ip;D2=u/3*d[:,None]*Ip
 H4={0:D0+sx*D2,2:D2}
 return H1,H2,H3,H4
def contribution(n,D):
 if n==1:return float(np.sum(D*D*ss))
 if n==2:
  I,J=np.nonzero(ok);return 2*float(np.sum(D[I,J]**2*ss[J]*ss[qidx[I,J]]))
 diag=float(np.sum(D*D*ss[None,:]*lookup(conv[n-1],W[:,None,:]-W[None,:,:])))
 cross=0.
 for p,k in enumerate(W):
  f=D[p]*ss;cross+=float(f@(lookup(conv[n-2],k-psum)@f))
 return math.factorial(n)*(diag/n+(n-1)*cross/n)
if __name__=='__main__':
 t=time.process_time();out=[]
 for held in (0,1):
  vals={};tot={}
  for n,H in enumerate(make_coeff(held),1):
   for j,D in H.items():
    v=contribution(n,D)*math.factorial(j)*sx**j;vals[f'{n},{j}']=v;tot[n+j]=tot.get(n+j,0)+v
  print(held,vals,tot,math.sqrt(sum(tot.values())),flush=True)
  out.append(dict(held=held,variance_by_high_x=vals,variance_by_total=tot,high_norm=math.sqrt(sum(tot.values()))))
 (PTH/'R5_A_HODGE_WICK_NORM_PREFLIGHT.json').write_text(json.dumps(dict(scope='exact-form Gaussian high vector Wick variance, floating preflight',rows=out,cpu=time.process_time()-t),indent=2)+'\n')
