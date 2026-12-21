"""Charge each true prefix with its readout at its physical time."""
from signed import *
from pricing import proposal
from tighter import cost4
def setup():
    occ=json.loads((endhome/'occ_low.json').read_bytes())
    high=json.loads((endhome/'tilt.json').read_bytes())
    for t,e in proposal().items():
        i,s,k=key(t)
        E=sum(e[x]for x in ['with_returns','up6','high'])**2
        M=np.array(high[t])
        M[:,:9]+=np.array(occ[t])
        assert M.shape==(2,11,10)
        occ2=np.minimum(M*M,np.arange(11)[:,None]*E)
        Z=np.zeros((12,10))
        Z[1:]+=np.sqrt(E+occ2[0])
        Z[:-2]+=np.sqrt(occ2[1,1:])
        Z*=sqrt(iv[idx[s[0][0]]])
        yield t,E,{():E,(0,):Z*Z}
def collect_all():
    old=read('prices')['all']
    rows={};save={}
    for t,E,terms in setup():
        i,s,k=key(t)
        H=np.sqrt(E.sum(0))
        U=np.sqrt(terms[0,].sum(0))
        v=np.array(old['rows'][t])
        calc=cost4(t,{'':H,'0':U},E)
        ideal=cost4(t,{'':H,'0':H/sqrt(f.q(s[0][0]))},E)
        save[t]=[v[0],calc,ideal]
        v[0]=min(v[0],calc)
        rows[t]=v.tolist()
    return dict(total=aggregate(rows,lambda _:True),initial=old['total'],comparison=save,rows=rows)
if __name__=='__main__':print(json.dumps(collect_all(),indent=1))
