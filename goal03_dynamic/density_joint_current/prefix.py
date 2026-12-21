"""Project shared stationary balls onto extra physical L z=0 constraints."""
from pathlib import Path
import sys,os,json
os.environ['OPENBLAS_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mark_center'))
import low
from low import F,ce,c,prod
sys.path.insert(0,str(here.parent/'density_shared_cam'))
import paired as p
def prefix():
    h,g,l,a,w=ce.low()
    low.xi=[x if low.q[i]-low.q[61]in(9,18,45)else F()for i,x in enumerate(low.xi)]
    z,y,ng=low.low(h,g,a,w)
    assert abs(ng-F(p.checked['N_g']))<F('1e-16')
    return h,g,l,a,w,z,y
