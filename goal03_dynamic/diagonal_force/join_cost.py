"""Distinct controls with and without analytic upstream transfer of the marked force."""
from pathlib import Path
from fractions import Fraction as F
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'late'))
import join as j
load=j.load
def run():
    j.install()
    m=j.m
    data=load('diagonal_force/prices')
    if '--propose' in sys.argv:return m.propose(data)
    old=load('tilted/prices')
    fixed=load('tilted/controls')
    for row,v in zip(old['pairs'],load('tilted_dual/upper'),strict=True):
        row['drift']=v
    out=m.run(data,load('diagonal_force/controls'))
    out['dual_alone']=m.run(old,fixed)['full']['sector_upper']
    out['fixed']=m.run(data,fixed)['full']['sector_upper']
    out['prior']=load('tilted/combined')['full']['sector_upper']
    return out
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
