"""Optional floating suggestion only; not imported by the rational certificate."""
import numpy as np
from direct import *
sys.path.insert(0,str(here0.parent/'density_compensate'))
import energy as e
def candidate():
    a,d,f=[np.asarray(v,dtype=float)for v in e.r.data('free')]
    s=1/np.sqrt(np.diag(f))
    a=a*s;d=d*s*s[:,None];f=f*s*s[:,None]
    tab={}
    for j in range(0,17,2):
        t,u=scales(F(j,100))
        v=np.linalg.solve(d+float(t/u)*f,a)*s
        tab[str(j)]=[format(x,'.14g')for x in v/v[0]]
    return tab
if __name__=='__main__':print(json.dumps(candidate(),indent=1))
