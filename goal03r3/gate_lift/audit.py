"""Audit every non-trigger and saturation input, without 283."""
from pathlib import Path
import sys,runpy
from restored import check,here,base
from verified import load
from verify import balls,p,weight,action,iv
if __name__=='__main__':
    assert __debug__
    action.partition()
    action.rigorous()
    runpy.run_path(str(here.parents[1]/'research095/check.py'))
    iv.dps=45
    p.choose()
    balls()
    weight.risk()
    assert weight.saturation()<iv.mpf('.000001276973')
    if '--products' in sys.argv:load()['run']()
    check()
