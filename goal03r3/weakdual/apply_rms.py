"""Propagate checked T4 to a single field and the normalized stopped contrast."""
from pathlib import Path
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
import sys
import m_shift
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'spectrum'))
import thermal,reverse
spec=spec_from_file_location('oldsingle',here.parent/'visible'/'shift'/'price.py')
old=module_from_spec(spec)
spec.loader.exec_module(old)

def carry(even,odd):
    thermal.iv.dps=45
    sq,R,rr=thermal.sq,thermal.R,thermal.rr
    cap=sq(thermal.energy(even,odd)*sum(thermal.cap(90)**i for i in range(48)))
    radial=R('.001375')
    e,o,joint=old.residual(rr(even**2*10**9),rr(odd**2*10**9))
    assert abs(cap-(joint-radial))<R('1e-28')
    print('old price joint incl radial, odd, even incl radial',joint.b,o.b,e.b,flush=True)
    new=thermal.n48(even,odd)
    assert new<=cap.b
    print('single field N48, additive polynomial',new,flush=True)
    stop=reverse.price(even,odd,base=F('.002493723'))
    print('conservative bridge before the remaining true-law transfer',stop,flush=True)

if __name__=='__main__':
    if len(sys.argv)==3:
        print('sensitivity only, externally supplied T4 even/odd RMS')
        carry(*map(F,sys.argv[1:]))
    else:
        assert len(sys.argv)==1
        from heat_profile import certify
        certify()
        o,e=m_shift.joint()
        carry(e,o)

