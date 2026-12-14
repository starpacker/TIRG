from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research210/static.py').read_text().split('for z,c,y')[0])
D,f,y=np.load(root/'research236/curve.npy').T
assert (D>=0).all() and (D>=16e-7*y*y-1e-15).all()
assert (a>=1e-7*f*f-1e-15).all() and (b>=1e-7*(f-4*y)**2-1e-15).all()
# Grid secant residual lambda*t/4096, charged outside
def calc(t):
 lam=t*.0004
 lam2=t*2e-7
 k=(350-50*t)*1e-6
 M=np.zeros_like(a)
 S=np.zeros_like(a)
 for j in range(33):
  z=j/32
  w=t*(1-z)
  T=(1-w)*a+w*b-w*(1-w)*D
  assert T.min()>-1e-14
  np.maximum(M,T-lam*z*z,out=M)
  np.maximum(S,np.maximum(0,T-k)**2-lam2*z*z,out=S)
 def upper(arr,cap):
  assert arr.max()<cap
  return -cap*np.expm1((np.log1p(-arr/cap).sum()+np.log(.00001))/N)
 v[0]=int(25000-round(1e7*k))
 loss=p*sum(v[j]*factorial(j)/F(39,10)**j for j in range(1,len(v)))
 return int(1e12*(upper(M,.0025)+float(loss)*1e-7))+1,int(1e15*(upper(S,(v[0]*1e-7)**2)+float(excess(v))*1e-14))+1
for j in range(11):
 print(j,*calc(j/10),flush=True)
