"""Rebuild the row, paired off-diagonal and grouped field prices on tilted moments."""
from pathlib import Path
from functools import cache
from fractions import Fraction as F
import json,sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tilted'))
from install import set_static,load,a
from fields import module

assert __debug__
def run():
    r=module('late_dual/row')
    jac=r.ctx
    mm,bp=jac['mm'],jac['bp']
    old=mm.angle
    assert mm is bp.shell.mm
    for fn in (mm.item,old,jac['mon'],jac['raw'],jac['pure'],bp.shell.shell,bp.shell.item):
        assert not fn.cache_info().currsize
    set_static(mm)
    @cache
    def merged(i,b,tag,p):
        return min(old(i,b,tag,p),a.slot_angle(i,b,tag,p))
    mm.angle=merged
    rows={str(k):r.row(k) for k in mm.K}
    fourth={str(k):[mm.weighted(i,4,j) for j in range(5)] for i,k in enumerate(mm.K)}
    off={i+j:r.offdiag(i,j) for i in 'acd' for j in 'acd' if i!=j or i=='d'}
    result=dict(rows=rows,fourth=fourth,off=off)
    for key,tbl in load('late_dual/row').items():
        for name,vec in tbl.items():
            v=result[key][name]
            result[key][name]=[bp.out(min(F(x),F(y))) for x,y in zip(v,vec,strict=True)]
    matrix={}
    for key,v in load('burn_stein/burn_prices')['fields'].items():
        k,m,d,p=map(int,key.split('-'))
        matrix[key]=[bp.out(min(F(x),bp.shell.shell(k,m,p,j,d))) for j,x in enumerate(v)]
    result['fields']=matrix
    return result

if __name__=='__main__':print(json.dumps(run(),indent=1))
