from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research210/static.py').read_text().split('for z,c,y')[0])
# 6 x 5 x 3, total failure <= .00045
for j in range(6):
 t=j/5
 for i in range(5):
  k=320+20*i-50*t
  B=a+t*(b-a)-k*1e-6
  D=t*(a-b)
  v[0]=int(25000-10*k)
  tail=float(excess(v))*1e-14
  cap=(v[0]*1e-7)**2
  for lam in (1,2,4):
   l=t*lam*1e-7
   r=l-D*D
   z=B*D
   y=np.maximum(np.maximum(0,B)**2,np.maximum(0,B+D)**2-l)
   m=(r>0)&(z>0)&(z<r)&(B>0)
   y[m]=B[m]**2+z[m]**2/r[m]
   assert y.max()<cap
   val=-cap*np.expm1((np.log1p(-y/cap).sum()+np.log(.000005))/N)
   print(j,i,lam,int((val+tail)*1e14)+1)
