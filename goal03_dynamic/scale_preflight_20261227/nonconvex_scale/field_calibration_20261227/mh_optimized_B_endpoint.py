"""Replay the frozen B support with improved certified resolvent cost.
Original B tail proof retained; no new samples."""
from pathlib import Path
from fractions import Fraction as F
import sys
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root/'direct'));import bound
atom=bound.oc.atom
old=atom.costs('B')
atom.d,atom.n,atom.g,atom.m=map(F,('.6254','.36216','10.35504','1.66871'))
atom.check()
new=atom.costs('B')
assert new<old
# Same original protected tail and support; revised test price varies linearly
# with directional budget. Re-run entire fixed-sign cert to independently verify.
bound.replay(bound.cfg())
bound.price(bound.cfg())
oldB=F('.0047792682470082')
newB=oldB-F('2.904')*(old-new)
print('exact subtraction safe B upper',bound.fmt(newB))
