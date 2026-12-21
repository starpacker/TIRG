"""Replay the signed transfers with the smaller static price."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'balance'))
import move as m
load=m.load
def install():
    r=load('joint/lag')
    r['stationary']=str(F(load('six/kernel')['stationary_coefficient'][0])*F(load('strong_static/stationary')['abs_upper']))
    m.load=lambda k:r if k=='joint/lag' else load(k)
def run():
    install()
    prices=load('shifted/units')
    if '--propose' in sys.argv:return m.propose(prices)
    result=m.run(prices,load('shifted/params'))
    result['prior']=load('strong_score/combine')['full']['sector_upper']
    assert F(result['full']['sector_upper'])<F(result['prior'])
    return result
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
