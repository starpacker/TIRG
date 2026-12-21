"""Directional interval for the lag term, separately reusable without the static ROM."""
from motion import *
def result():
    receipt=json.loads((folder/'first.json').read_bytes())
    sweep=json.loads((folder/'sweep.json').read_bytes())
    low=receipt['contact']
    var={int(n):F(mass)for n,mass in low['by'].items()}
    checks={}
    for n in (7,8):
        rows=sweep[str(n)]
        assert len(rows)==32 and all(ops>=words>0 and 0<s<2**127 for ops,words,s in rows)
        sq=F(sum(s for _,_,s in rows),10**30)
        assert sq<var[n]
        var[n]=sq
        checks[n]=dict(operations=sum(x[0]for x in rows),orbits=sum(x[1]for x in rows),L2square=old.fmt(sq))
    std=old.sigma*old.sq(sum(var.values()))
    m0,m1=map(F,receipt['contact_weight'])
    g0,g1=map(F,low['mean'])
    assert 0<m0<=m1 and 0<g0<=g1
    w=F(receipt['motion']['price'])+m1*std
    lo=m0*g0-w
    hi=m1*g1+w
    return dict(scope='1e6 H_lag / (2 K(h)), additive after the separate static action',
        coverage=checks,contact_sd=old.fmt(std),contact_price=old.fmt(m1*std),
        center=[old.fmt(m0*g0,False),old.fmt(m1*g1)],
        motion=receipt['motion']['price'],lower=old.fmt(lo,False),upper=old.fmt(hi),absolute=old.fmt(max(-lo,hi)))
if __name__=='__main__':
    data=json.loads(json.dumps(result()))
    print(json.dumps(data,indent=1))
    out=folder/'combined.json'
    if '--write'in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
