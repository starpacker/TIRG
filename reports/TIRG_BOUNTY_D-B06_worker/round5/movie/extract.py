"""No simulation. Four leaves and one root, previously archived only."""
import sys
from pathlib import Path
import numpy as np
from scipy.special import expit
here=Path(__file__).resolve().parent
root=here.parents[2]
sys.path.insert(0,str(root/'track/replay'))
from analysis import allrows
def load():
    ops=allrows()
    s,r=ops['raw'],ops['sixteen_reflected']
    lp,lt,z,zt,st,ct,aa,ar=np.load(root/'advance/joint/full.npy').transpose(2,0,1)
    p=expit(lt-lp+np.log(zt/z))
    assert s.shape==(64,5) and (p>0).sum()==318
    return s+p*(st-s), r+p*(ct+aa+ar-r)
s,r=load()
np.savetxt(here/'frozen64.csv',np.column_stack((s,r)),fmt='%.17g',delimiter=',',header='S_root,S_1,S_2,S_3,S_4,V_root,V_1,V_2,V_3,V_4')
