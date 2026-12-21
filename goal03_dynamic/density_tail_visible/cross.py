"""Compare a shell-invariant six-real-mode view by two independent Gaussian moment methods."""
import diagram as d
import moments_ou as u
from math import comb
from fractions import Fraction as F
def check():
    orig=u.load
    K=[(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0),(0,0,-1)]
    u.load=lambda src:{'orbit':dict(visible=K)} if src=='sensor_row/price' else orig(src)
    try:
        z=u.report('orbit',6)
    finally:u.load=orig
    t=d.result(9)
    assert [row['graphs']for row in t.values()]==[2,4,13,36,131]
    for j,row in t.items():
        a,b=map(F,row['central'])
        c,e=map(F,z['central'][int(j)])
        assert c<=b and a<=e
        print('power',j,'wedge',float(a),float(b),'trace',float((c+e)/2))
if __name__=='__main__':check()
