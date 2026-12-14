from pathlib import Path
import numpy as np
home=Path(__file__).resolve().parent
for n in (8,16,32):
 for b in (0,1):
  for a in (0,1):
   f=np.loadtxt(home/f'n{n}pair{b}{a}.txt').reshape(8,4,-1)
   l=f[:,1,:]
   assert np.max(abs(l[:,7]-l[:,9]))<1e-14
   if n==1:assert abs(f[:,:,:7]-np.loadtxt(home.parent/f'research207/pair{b}{a}.txt').reshape(8,4,-1)).max()<1e-12
   print(n,b,a,*[f'{x:.8g}' for x in [*l[:,5:7].mean(0),2*(l[:,7]**2).mean(),2*l[:,8].mean(),l[:,4].min(),l[:,4].max()]])
