from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn,fftfreq
from mpmath import iv
iv.dps=30
root=Path(__file__).resolve().parents[1]
v=np.load(root/'out/steady/anchor.npz')['var'][2]
assert .000223<v<.000224
l=-2025/(4*iv.sqrt(iv.pi*iv.mpf(['.000223','.000224'])))
print(l)
n=13
k=np.arange(n)*2*np.pi/n
x,y,z=np.meshgrid(k,k,k,indexing='ij')
e=np.sqrt(2)*np.cos(x+2*y)
K=3*np.stack(np.meshgrid(*([fftfreq(n)*n]*3),indexing='ij'))
mask=(K*K).sum(0)<81.5
assert mask.sum()==123
P=lambda u:ifftn(mask*fftn(u)).real
A=lambda u:P(e*e*u/2)
grad=lambda u:ifftn(1j*K*fftn(u),axes=(-3,-2,-1)).real
C=P(e**3/6)
F=P((grad(e)**2).sum(0))
Dj=lambda u:P(e*C*u)+A(A(u))
for u,b in [(A(1),.5),(A(e),.75*e),(C,e/4),(A(C),3*e/16),(F,45),(Dj(1),.5)]:
 assert np.max(abs(u-b))<1e-10
for a in K[:,mask].T:
 for fun in (np.sin,np.cos):
  r=fun(a[0]*x/3+a[1]*y/3+a[2]*z/3)
  assert abs(np.mean(e*(grad(e)*grad(r)).sum(0)))<1e-10
  assert abs(np.mean(Dj(r)*F)-22.5*r.mean())<1e-10
print('all Fourier directions checked')
