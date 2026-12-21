"""Preserve identical histories while recomputing signed coefficients."""
from install import here,sys,json,load,F
sys.path.insert(0,str(here.parent/'late'))
import join as j
def run():
    j.install()
    m=j.m
    data=load('tilted/prices')
    if '--propose' in sys.argv:return m.propose(data)
    params=load('tilted/controls')
    old=load('late/params')
    t=m.run(data,params)
    t['fixed']=m.run(data,old)['full']['sector_upper']
    rows=load('late/combined')
    t['prior']=rows['full']['sector_upper']
    assert F(t['full']['sector_upper'])<F(t['prior'])
    return t
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
