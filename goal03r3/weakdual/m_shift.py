"""Apply the real Fourier displacement improvement to the same 49 events."""
from pathlib import Path
import sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
sys.path.insert(0,str(base.parent/'pupil'/'audit'))
import symmetric_forward as sf
from symmetric_forward import T
import ball_moment

def curve(top,bulk):
    points=T.mbounds() if bulk else []
    vals=top[:,-len(T.ms):]
    s=ball_moment.radius()
    slack=F(999)
    for j,k in enumerate(T.ranks):
        q=T.enlarge(int(k),0.,False)
        for i,t in enumerate(T.ms):
            r=s*F(float(t))
            value=F(float(vals[j,i]))
            slack=min(slack,value-ball_moment.small(t))
            M=q+F('1.02')*r
            v=1+F(3,4)/(38+F(11,5)*M*M)
            x=q+r*v
            assert 0<x<=M
            points.append((value,T.qfun(x)[1]))
    assert slack>0
    print('49 scalar radius scale, minimum low field slack',s,float(slack),flush=True)
    return T.monotone(points)

def joint():
    old=sf.curve
    try:
        sf.curve=curve
        return sf.joint(extra=True)
    finally:
        sf.curve=old
if __name__=='__main__':
    from heat_profile import certify
    certify()
    if '--check' in sys.argv:
        import numpy as np
        print('scalar curve test',len(curve(np.load(base/'upper.npz')['top'],False)))
    else:joint()

