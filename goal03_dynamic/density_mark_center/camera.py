"""A restricted polarization, valid for every functional on the same three shells."""
import low as prefix
from fixed import *
def camera(space):
    keep=prefix.xi
    prefix.xi=[v if prefix.q[i]-prefix.q[61] in (9,18,45) else F()for i,v in enumerate(keep)]
    try:return dict(shells=[9,18,45],**collect(space))
    finally:prefix.xi=keep
if __name__=='__main__':
    d=camera(Path(sys.argv[1]))
    print({t:d[t]for t in ['k','alpha','weight','constant','Z0','gamma_P','N_g','direct']})
    if '--store'in sys.argv:
        with (here/'camera.json').open('x',encoding='ascii')as f:json.dump(d,f,separators=(',',':'));f.write('\n')
    else:assert d==read('density_mark_center/camera')
