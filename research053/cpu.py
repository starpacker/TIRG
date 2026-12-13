from pathlib import Path
import time,numpy as np
root=Path(__file__).resolve().parents[1]
while not (root/'research053/auditfields.npy').exists():time.sleep(3)
fields=np.load(root/'research053/auditfields.npy').reshape(-1,13,13,7)
# Independent execution of archived NumPy arithmetic. Use three states per block.
rows=[(j//3,j%3,x) for j,x in enumerate(fields)]
stage=(root/'research047/run.py').read_text().split('from scipy.fft')[1].split('data=[]')[0]
stage='from scipy.fft'+stage.replace('from parity_reference import n as old','old=13')
d=.001
here=root/"research053"
exec(stage)
src=(root/'research047/fast.py').read_text()
exec(src.split('code="""')[1].split('"""')[0])
v=[]
for i,j,X in rows:
 F=ft((inv(1j*ks*X)**2).sum(0))
 for s in [-1,1]:
  for dum in (0,1):
   pts=np.cos(np.pi*(np.arange(5)+.5)/5)
   vals=calc(np.repeat(X[None],5,0),F,s,.073*(1+pts),dum)
   co=dct(vals,axis=0,type=2)/5
   rad=tail(X,F)+abs(co[1:]).sum(0)
   v.append([i,j,s,dum,*(co[0]/2-rad),*(co[0]/2+rad)])
v=np.array(v)
src=(root/'research048/run.py').read_text()
extra=(root/'research048/direct.py').read_text().split('code="""')[1].split('"""')[0]
res=[]
exec(('from scipy.special import ndtr\ndef mass('+src.split('def mass(')[1].split('np.savetxt')[0]).replace(' B=sd*sd',extra+' B=sd*sd'))
lower=w.copy()
src=(root/'research049/run.py').read_text()
exec('import math'+src.split('import math')[1].split('np.savetxt')[0])
raw=np.array(raw)
W=weights
src=(root/'research049/cost.py').read_text()
exec('hist='+src.split('hist=')[1].split('c=np.array(out)')[0].replace('np.where','np.where'))
p=np.array(out).reshape(-1,2,64).mean(1)
ref=[]
for j in range(96):
 z=np.load(root/'research053'/('block%03d.npz'%j))
 ref.extend(z['vals'][[0,-1,z['score'].argmax()]])
err=np.array(ref)-p
print('CPU GPU differences',np.min(err),np.max(err))
assert err.min()>-1e-12 and err.max()<1e-7
np.savetxt(root/'research053/auditcost.csv',p,delimiter=',')
