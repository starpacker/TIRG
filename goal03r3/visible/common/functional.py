"""Bound the exact transition acting on bounded dual tests.
Separate post-processing of the frozen U price, without a capped transport.
"""
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import csv,sys
from fractions import Fraction as F
import importlib.util
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('common_price',here/'quote.py')
p=importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)
R,rr,iv=p.R,p.rr,p.iv
def exact_bound(r2,alpha,beta):
    # Sup_{t>=0} 2 r sqrt(alpha t+beta) - t <= alpha r^2+beta/alpha.
    return (alpha*r2+beta/alpha).b
@lru_cache(None)
def coefficients():
    table=here.parents[2]/'research338/excess.csv'
    assert sha256(table.read_bytes().replace(b'\r\n',b'\n')).hexdigest()=='efc19e764987a9a66c49cc918eaea1a7c718aacacda25f176b3b2eefb50b9c79'
    out=[]
    with table.open() as fp:
        for k,v in csv.reader(fp):
            k=int(k)
            q=R(2*k)/100000
            a=iv.exp(q)
            s=R(int(v))/10**36
            assert a>1 and s>0
            A=(iv.exp(48*q)-1)/(a-1)
            B=25*s/32*(A-48)/(a-1)
            assert A>48 and B>0
            out.append((k,A,B))
    assert len(out)==469 and out[0][0]==400 and out[-1][0]==4700
    return out
def transfer(r):
    return min(((R('1.09')*exact_bound(r*r,A,B)).b,k,A.b,(B/A).b)
               for k,A,B in coefficients())
def compare(even,odd):
    r=p.prior.residual(even,odd)
    old,key,q,tv=p.transfer(r)
    cost,k,A,b=transfer(r)
    print('T4, original cap, old price, exact-kernel index, A, B/A, new price',
          *map(float,(F(even),F(odd),key,old,k,A,b,cost)))
    return cost
def quote(even,odd,kappa=None):
    u=p.static()
    cost=compare(even,odd)
    d=p.barrier()
    extra=16*(R('.692')*R('.000017922201')+R('.000000332819'))
    assert R('.000429479')-R('.00029918933')+extra<R('.000334050')
    x=rr(u)+R('.000334050')+cost+d
    delta=(x/(1-iv.exp(-R('1.37')))).b
    js=(R('.799')*delta).b
    I=(R('3.415')*delta+p.prior.fee(R('.60'))).b
    print('A upper, B mixture JS, D_v',I,js,delta)
    if kappa is None:return I,js,delta
    assert F(kappa)>=0
    B=p.prior.line(rr(kappa)+js)
    print('B direction upper with external kappa',B)
    return I,js,delta,B
if __name__=='__main__':
    args=sys.argv[1:]
    if not args or args==['compare']:
        f=quote if not args else compare
        print('Hypothetical T4 inputs, integer 1e-9 units.')
        for e,o in [(0,0),(150000,0),(0,260000),(150000,150000),(150000,260000),(260000,260000)]:
            f(e,o)
    else:
        assert len(args) in (2,3)
        print('Conditional on supplied T4 inputs, recorded tests and numerical assumptions.')
        quote(*args)
