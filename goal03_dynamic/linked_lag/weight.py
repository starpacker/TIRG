"""Exact-in-degree Bernstein exponential moments, with optional physical links."""
from fractions import Fraction as F
from math import factorial as fac,prod
from functools import cache
from pathlib import Path
from copy import deepcopy
from importlib.util import spec_from_file_location,module_from_spec
import sys,json
here=Path(__file__).resolve().parent
spec=spec_from_file_location('linked_lag_check',here/'check.py')
L=module_from_spec(spec)
spec.loader.exec_module(L)
m=L.m
load=L.load
assert __debug__

@cache
def moment(i,p,n):
    N=m.N
    r=m.h*(m.Q-m.q[i])
    assert 0<r<F(2,5) and p in range(4) and n in range(N+1)
    x=r*p
    pref=sum(x**j/fac(j) for j in range(36))+2*x**36/fac(36)
    acc=sum(r**j/fac(j)*F(prod(range(n+1,n+j+1)),prod(range(N+2,N+j+2)))
            for j in range(23))+2*r**23/fac(23)
    return pref*acc/(N+1)

def weighted(base):
    def relation(pr):
        rank=0
        for w,center,a,kind in base(pr):
            if kind in ('late','late_M','late_R'):
                # The late generator yields one C,R,M triple per index.
                i='ad'[rank//(12*(m.N+1))]
                p=rank//(3*(m.N+1))%4
                n=rank//3%(m.N+1)
                assert kind==('late','late_R','late_M')[rank%3]
                tag=i+str(p)
                assert 'cL'+tag+'_'+str(n) in a and center==0
                fee=F(pr['labels'][tag][kind])*moment(i,p,n)
                assert 0<=fee<w
                w=fee
                rank+=1
            yield w,center,a,kind
        assert rank==24*(m.N+1)
    return relation

def configure(data,links=True,weighted_late=True,dual=None):
    """Return (generator module, independent price copy) for propose or run.

    data has the same structure as diagonal_force/prices. Optional dual entries
    use string triangle indices and V,S upper prices with A+V=S as observables.
    Existing dual bounds are still valid under price improvements for the same
    process. Do not combine weights from different process definitions.
    """
    pr=deepcopy(data)
    assert len(pr['pairs'])==344
    m.relation=L.relation if links else L.before
    m.pairrows=L.pairrows if links else L.pairs
    if weighted_late:m.relation=weighted(m.relation)
    if links:
        if dual is None:dual=load('linked_lag/prices')
        assert len(dual)==45
        pr['pairs']+=[{} for _ in range(688)]
        for key,row in dual.items():
            idx=int(key)
            a=sum(map(F,pr['pairs'][idx].values()))
            unit=L.split(a,F(row['V']),F(row['S']))
            for off,x,tag in zip((0,344,688),unit,('force_A','force_V','force_AV')):
                pr['pairs'][idx+off]={tag:x}
    return m,pr

def run():
    data=load('diagonal_force/prices')
    links='--plain' not in sys.argv
    b,pr=configure(data,links)
    if '--propose' in sys.argv:return b.propose(pr)
    tag='weighted' if links else 'plain'
    values=load('linked_lag/'+tag+'_params')
    result=b.run(pr,values)
    result['prior']=load('diagonal_force/combined')['full']['sector_upper']
    result['old_controls']=b.run(pr,load('diagonal_force/controls'))['full']['sector_upper']
    return result
if __name__=='__main__':print(json.dumps(run(),indent=1))
