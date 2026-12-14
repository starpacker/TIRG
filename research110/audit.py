from pathlib import Path
import numpy as np
from fractions import Fraction as F
here=Path(__file__).resolve().parent
for sub in ['research110','research111']:
 v=np.loadtxt(here.parent/sub/'radial.txt')
 print(sub,len(v),v[:,:2].mean(1).min())
 assert all(sum(3**i*abs(F(float(x))) for i,x in enumerate(a))<6 for a in v[:,2:].reshape(-1,7))
