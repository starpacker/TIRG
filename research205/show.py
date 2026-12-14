from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
for b in (0,1):
 for a in (0,1):
  v=np.loadtxt(here/f'jack{b}{a}.txt').reshape(8,4,9)
  for j in range(4):
   m=v[:,j,:]
   print(b,a,j,*[f'{x:.8g}' for x in [m[:,4].mean(),m[:,5].mean(),m[:,7].mean()+1.94e-10,m[:,4].min(),m[:,4].max()]])
