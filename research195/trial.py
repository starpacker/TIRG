from scipy.special import ndtr,ndtri
import numpy as np
for x in [1e-4,.001,.005,.02,.04,.06]:
 t=np.linspace(0,.3,500)
 d=ndtr(ndtri(x)+t)
 print(x,(d/(x**(31/32)*np.exp(15.5*t*t))).max())
