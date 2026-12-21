"""Price the fifth sector with and without the pre-onset contribution."""
from price import *
assert __debug__
def solve(d,s,band):
    sig,E,Z,M=rate_bounds(band)
    units=[list(map(F,row))for row in d['units']]
    costs=mark(units,band)
    gross=sum(costs.values())
    result={}
    for k,v in s['prices'].items():
        a,b=map(F,v['center'])
        err=min(sig*F(v['rms']),root(E)*F(v['negative']))
        result[k]=dict(static=[out(a-err,False),out(b+err)],
            combined=[out(a-err-gross,False),out(b+err+gross)])
    return dict(band=band,cost={k:out(v)for k,v in costs.items()},total=out(gross),ranges=result)
def compute():
    d=read('density_five/dynamic')
    s=read('density_five/prices')
    a=read('density_high/summary')
    rows={}
    for band in ('133','144'):
        p=solve(d,s,int(band))
        lo=F(p['ranges']['inside']['combined'][0])
        p['partial_132_J6_and_inside']={k:out(lo+F(v['after']),False)for k,v in a['bands'][band]['rows'].items()}
        rows[band]=p
    return dict(bands=rows,unit='1e-6',full_sign=None,gate_D=False,reopen=False)
if __name__=='__main__':print(json.dumps(compute(),indent=1))
