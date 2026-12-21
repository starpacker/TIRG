"""Reprice the marked Jacobian and its zero-output row in one fresh process."""
from pathlib import Path
import json,sys
from fractions import Fraction as F
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.jac_cost import check as jac
from goal03_dynamic.shifted_audit import row
from goal03_dynamic.tilted import install
assert __debug__ and jac.field is row.field and jac.projected is row.projected

def load(name):return json.loads((here.parent/(name+'.json')).read_bytes())
def configure():
    mm=jac.mm
    assert mm is jac.bp.st.mm
    old=mm.angle
    for func in (jac.pure,jac.mon,jac.raw,old,jac.bp.st.absolute,jac.bp.st.base):
        assert not func.cache_info().currsize
    a=install.set_angles()
    raw=load('burn_stein/transfer')
    before=load('strong_angular/supports')
    mixed=load('tilted/mixed')
    new=load('tilted/checked')
    for p,x in raw.items():
        if p not in mixed:
            assert a.inputs[p]==x and a.planes[p]==before[p]
            continue
        assert a.planes[p]==before[p]+new[p]['rows']
        assert F(a.inputs[p]['s'])==min(F(x['s']),F(mixed[p]['s']))
        for j,item in x['steps'].items():
            for name in ('moment','gradient'):
                assert F(a.inputs[p]['steps'][j][name])==min(F(item[name]),F(mixed[p]['steps'][j][name]))
    @cache
    def angle(i,b,tag,r):
        assert tag==(0,0,0)
        return min(old(i,b,tag,r),a.slot_angle(i,b,tag,r))
    mm.angle=angle

def run():
    configure()
    data=jac.run()
    old=load('jac_cost/checked')['upper']
    past=load('shifted_audit/row')
    result={}
    for k,table in data['upper'].items():
        assert all(F(x)<=F(y) for x,y in zip(table,old[str(k)],strict=True))
        zero=[min(x,F(y)) for x,y in zip(row.row(k),table,strict=True)]
        direction=[(1-row.delta)*x+row.delta*F(y) for x,y in zip(zero,table,strict=True)]
        result[k]=dict(zero=list(map(jac.out,zero)),direction=list(map(jac.out,direction)))
        for key,arr in result[k].items():
            assert all(F(x)<=F(y) for x,y in zip(arr,past[str(k)][key],strict=True))
    return {'checked':data,'row':result}

if __name__=='__main__':
    values=run()
    if '--write' in sys.argv:
        for name,data in values.items():
            (here/(name+'.json')).write_text(json.dumps(data,indent=1)+'\n',encoding='utf8',newline='\n')
        print(json.dumps(dict(upper=values['checked']['upper'],row=values['row']),indent=1))
    else:print(json.dumps(values,indent=1))
