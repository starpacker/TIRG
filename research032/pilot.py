from pathlib import Path
import numpy as np,runpy
here=Path(__file__).resolve().parent
z=runpy.run_path(str(here.parent/'research024/transfer.py'))
for k,path in enumerate(z['ctx']['paths']):
 data=z['collect'](path)
 for i in range(4):
  j=4*k+i
  p=np.load(here.parent/'research027'/('movie%d.npz'%j))
  x,y=np.array([[a[i],b[i]] for a,b,*_ in data[:64]]).T
  t=p['take'][:64]
  a=.0
  shifts=[]
  for flag in t:
   b=a+.001*(2.28-2.68*a)
   shifts.append([a,b])
   if flag:a=b
  a,b=np.array(shifts).T
  def val(key,u,v):
   return np.einsum('ijk,ij,ik->i',p[key][:64],np.vander(u,7,increasing=True),np.vander(v,7,increasing=True))
  A=val('A',x,y)
  def bern(A):return np.minimum(A,0),-np.expm1(np.minimum(A,0))
  l,r=bern(A)
  ll=[]
  for s in [-1,1]:
   u,v=x+s*a,y+s*b
   D=val('A',u,v)
   m,q=bern(D)
   cost=((np.exp(l/2)-np.exp(m/2))**2+(np.sqrt(r)-np.sqrt(q))**2)/2
   gauss=val('L',u,v)-val('L',x,y)+s*val('S',u,v)-p['V'][:64,0]
   flag=(m-l)[t].sum()+np.log(q[~t]/r[~t]).sum()
   ll.append([gauss.sum(),flag])
   print(j,s,'reject',sum(~t),'lost',sum((q==0)&~t),'maxDelta',max(abs(D-A)),'sumH2',cost.sum(),'logFlag',flag)
  g,f=np.array(ll).T
  mix=lambda w:np.logaddexp(*w)-np.log(2)
  print('mix',j,mix(g),mix(g+f),mix(g+f)-mix(g))
  np.savez(here/('base%d.npz'%j),x=x,y=y,a=a,b=b)
