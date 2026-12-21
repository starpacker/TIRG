"""Rebuild the centred score payments separately in Y,V using the new moment tables."""
from install import load,here,F,json,sys
sys.path.insert(0,str(here.parent/'shifted_audit'))
import recheck as rr
from score import get
if __name__=='__main__':
    assert __debug__
    rr.get=get
    for tag,part in [('tilted/split','candidate'),('shifted/split','fixed')]:
        for key,vec in load(tag).items():
            k,p=map(int,key.split('_'))
            result=rr.check(k,p,vec,load('tilted/score')[key][part],True)
            assert result['corners']==8
    print('24 shifted-score rows, 192 cones checked.')
