"""No physical samples. Gaussian high-mode Wick algebra, numerical preflight.
Exact combinatorial formulas; floating convolutions and moments NOT directed."""
from pathlib import Path
import sys,json,itertools,math,time
import numpy as np
from scipy.signal import fftconvolve
OUT=Path(__file__).resolve().parent;sys.path.insert(0,str(OUT.parent.parent))
from passive_conditional_high_dual_qmc import *
from passive_conditional_dual_shell_R5 import expanded
OUT=Path(__file__).resolve().parent;BASE=OUT.parent.parent
R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;mass=2.9078145815721927;u=M.u;g=M.g;r=float(M.rs[0])
keys=np.asarray([k for k in M.keys if tuple(k)!=(0,0,0)],int);n=len(keys);assert n==514
K=9*np.sum(keys*keys,axis=1);var=1/(K+mass);S0=var.sum()
modes={tuple(k):i for i,k in enumerate(keys)};pos=np.array([M.idx[tuple(k)]for k in keys]);inv={i:j for j,i in enumerate(pos)}
qsum=keys[:,None,:]+keys[None,:,:]
def dense(V,ks,rad):
 a=np.zeros((2*rad+1,)*3);a[tuple((ks+rad).T)]=V;return a
# integer convolution domains; only floating preflight values.
g1=dense(var,keys,R);conv={1:g1,2:fftconvolve(g1,g1),3:fftconvolve(fftconvolve(g1,g1),g1)}
def lookup(a,coord,rad=None):
 rad=(a.shape[0]-1)//2 if rad is None else rad
 idx=coord+rad;mask=np.all((idx>=0)&(idx<=2*rad),axis=-1);v=np.zeros(mask.shape);v[mask]=a[tuple(idx[mask].T)];return v
def Gpoly(rng):return None
def wk(n,v=1/mass):
 return 0. if n%2 else math.factorial(n)/(2**(n//2)*math.factorial(n//2))*v**(n//2)
def moment(c):
 return sum(a*wk(i)for i,a in enumerate(c))
def square(c):return np.convolve(c,c)
def poly_mul(a,b):return np.convolve(a,b)
def gram_poly(F,W):
 # F shape (observations, degree+1), W weights
 return np.array([sum(np.sum(W*F[:,j]*F[:,k])for j in range(F.shape[1])for k in range(F.shape[1])if j+k==i)for i in range(2*F.shape[1]-1)])
def fourth_poly(F,W):
 # output polynomial sum W*f(x)^4
 sq=np.stack([sum(F[:,j]*F[:,k]for j in range(F.shape[1])for k in range(F.shape[1])if j+k==i)for i in range(2*F.shape[1]-1)],axis=1)
 return gram_poly(sq,W)
def coeff_matrix(beta):
 a=list(setup(M));ip,iq,il=a[:3];a[3]=a[3]*((ip!=M.i0)&(iq!=M.i0)&(il!=M.i0))[None,:];e=expanded(M,a)
 cc=e[5]+np.einsum('ki,k->i',e[3],beta)
 out=np.zeros((n,n))
 for p,q,l,c in zip(ip,iq,il,cc):
  if q in inv and l in inv:out[inv[q],inv[l]]=c
 assert np.max(abs(out-out.T))<1e-12
 return out
def f_norm_and_charge(c,d):
 w=var[:,None]*var[None,:];pkeys=np.asarray(M.keys,int);pmode={tuple(k):i for i,k in enumerate(pkeys)}
 a=np.zeros(len(pkeys));a2=np.zeros(len(pkeys))
 for i,j in itertools.product(range(n),repeat=2):
  pi=pmode.get(tuple(qsum[i,j]))
  if pi is not None:
   a[pi]+=w[i,j]*c[i,j];a2[pi]+=w[i,j]*c[i,j]**2
 # U2
 U2=float(np.dot(a2,lookup(conv[d-2],-pkeys)))
 # U1 uses q+l+a residual and 1 or 2 leftover modes.
 U1=0.;S1=[]
 for q,k in enumerate(keys):
  F=var*c[q]
  z=lookup(conv[d-3],-qsum-k)
  U1+=var[q]*float(F@(z@F))
 # U0
 if d==4:U0=float(np.sum(a*a))
 else:U0=float(a@(lookup(g1,-pkeys[:,None,:]-pkeys[None,:,:])@a))
 norm=(U2+2*(d-2)*U1+math.comb(d-2,2)*U0)/math.comb(d,2)
 # Symmetrized coefficient² <= average pair². Charge block bounds for r=1,2.
 A2=dense(a2,pkeys,R)
 C=var[:,None]*var[None,:]*c*c
 blocks=[]
 for rr in range(1,d):
  if rr>d/2:
   blocks.append(blocks[d-rr-1]);continue
  rad=rr*R;T=np.array(list(itertools.product(range(-rad,rad+1),repeat=3)))
  # keep only potentially nonzero charges
  t=T
  def sk(k,coords):
   if k==0:return np.all(coords==0,axis=-1).astype(float)
   return lookup(conv[k] if k in conv else fftconvolve(conv[k-1],g1),coords)
  def term2(r0,t0):
   if r0<2:return np.zeros(len(t0))
   a=lookup(A2,t0) if r0==2 else lookup(fftconvolve(A2,conv[r0-2]),t0)
   return a*sk(d-r0,-t0)
  M2=term2(rr,t);M0=term2(d-rr,-t)
  # split one pair endpoint on each side
  M1=np.zeros(len(t))
  for i in range(0,len(t),256):
   z=t[i:i+256];a=sk(rr-1,z[:,None,:]-keys[None,:,:]);b=sk(d-rr-1,-z[:,None,:]-keys[None,:,:])
   M1[i:i+len(z)]=np.sum((a@C)*b,axis=1)
  upper=(math.comb(rr,2)*M2+rr*(d-rr)*M1+math.comb(d-rr,2)*M0)/math.comb(d,2)
  upper=np.maximum(0,upper)
  # An exact *upper* for each block would give contraction <= min(sum upper², max upper*norm).
  ratio=min(1.,float(np.sum(upper**2)/norm**2),float(np.max(upper)/norm))
  blocks.append(ratio)
 factor=3.
 for rr,ratio in enumerate(blocks,1):
  factor+=ratio*(math.comb(d,rr)**2+(math.factorial(rr)*math.comb(d,rr)**2)**2*math.factorial(2*d-2*rr)/math.factorial(d)**2)
 variance=math.factorial(d)*norm
 return dict(U2=U2,U1=U1,U0=U0,norm=norm,variance=variance,max_block_ratio=blocks,factor=factor,L4=(factor*variance**2)**.25)
def do(beta,w):
 c=coeff_matrix(beta);negix=np.array([modes[tuple(-k)]for k in keys])
 T0=np.sum(var*c[np.arange(n),negix]);cs=c@var
 # trace f4(q,-q).
 trace4=(T0+2*(cs+cs[negix])+S0*c[np.arange(n),negix])/6.
 h2=np.zeros((n,6));h2[:,1]=r*g*K-u*w[0]/2+3*u*trace4;h2[:,3]=u*g*K/6-u*w[1]/2;h2[:,5]=-u*w[2]/2
 # m+q+l=0 triple; ordered enumeration.
 i,j=np.nonzero(np.all(abs(qsum)<=R,axis=-1));k=np.array([modes.get(tuple(-qsum[a,b]),-1)for a,b in zip(i,j)]);ok=k>=0;i=i[ok];j=j[ok];k=k[ok]
 cip=c[i,j];cjq=c[j,k];ckp=c[k,i];sm=cip+cjq+ckp
 trace5=(T0+2*(cs[i]+cs[j]+cs[k])+S0*sm)/10.
 h3=np.zeros((len(i),5));h3[:,0]=(cip*(K[k]+r)+cjq*(K[i]+r)+ckp*(K[j]+r))/3-u*w[0]/6+(5*u/3)*trace5
 h3[:,2]=u/6*sm-u*w[1]/6;h3[:,4]=-u*w[2]/6
 V2=2*gram_poly(h2,var**2);E4_2=3*moment(square(V2))+48*moment(fourth_poly(h2,var**4))
 ww=var[i]*var[j]*var[k];V3=6*gram_poly(h3,ww)
 # Block Frobenius masses for r=1,2 identical; one-charge scalar exact contraction.
 block=np.zeros((n,9))
 for q in range(n):
  mask=i==q;block[q]=gram_poly(h3[mask],ww[mask])
 C3=sum(moment(square(x))for x in block)
 # From generic moment product formula (see parent root's existing exact charge implementation).
 fcoef=0.
 for rr in (1,2):fcoef+=math.comb(3,rr)**2+(math.factorial(rr)*math.comb(3,rr)**2)**2*math.factorial(6-2*rr)/math.factorial(3)**2
 E4_3=3*moment(square(V3))+math.factorial(3)**2*fcoef*C3
 f4=f_norm_and_charge(c,4);f5=f_norm_and_charge(c,5)
 L4=[E4_2**.25,E4_3**.25,u/2*wk(4)**.25*f4['L4'],u/6*f5['L4']]
 V=[moment(V2),moment(V3),(u/2)**2*wk(2)*f4['variance'],(u/6)**2*f5['variance']]
 ev=L4[0]+L4[2];od=L4[1]+L4[3]
 total=(ev**4+6*ev**2*od**2+od**4)**.25
 return dict(h2_var=V[0],h3_var=V[1],f4=f4,f5=f5,component_variance=V,gaussian_RMS=np.sqrt(sum(V)),component_L4=L4,parity_combined_L4=total,triangle_L4=sum(L4),density_transferred_a_w_RMS=np.sqrt(1.743719147264641)*total,zero_conditional_gaussian_mean_removed=True,high_modes=n,triple_count=len(i))
if __name__=='__main__':
 start=time.process_time();old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];rows=[]
 for i,a in enumerate(old):
  w=next(q['w_coeff']for q in wc if q['held']==i and q['config']=='energy'and q['reg']==.0001)
  z=do(np.asarray(a['beta']),np.asarray(w));print(i,z,flush=True);rows.append(dict(held=i,**z))
 (OUT/'R5_AW_GAUSSIAN_CHAOS_NOMINAL.json').write_text(json.dumps(dict(scope='algebraic Wick preflight, floating noncertified; no physical acquisition',rows=rows,cpu_seconds=time.process_time()-start),indent=2)+'\n')
