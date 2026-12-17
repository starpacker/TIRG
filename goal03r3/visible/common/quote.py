"""Original A direction price plus B mixture JS price. No integration.

Usage: python -B quote.py EVEN ODD [KAPPA]
EVEN and ODD are T4 RMS residuals, before all transfers, in units 1e-9.
The optional KAPPA is in nats for the true fixed-sign movie.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import sys,importlib.util
here=Path(__file__).resolve().parent
ashen=here.parent/'ashen'
sys.path.insert(0,str(ashen))
spec=importlib.util.spec_from_file_location('ashen_quote',ashen/'quote.py')
prior=importlib.util.module_from_spec(spec)
spec.loader.exec_module(prior)
R,iv,rr=prior.R,prior.iv,prior.rr
iv.dps=48
def sources():
    for row in (here/'freeze.sha256').read_text('utf-8-sig').splitlines():
        dig,p=row.split()
        assert sha256((here/p).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==dig,p
    prior.verify_inputs()
    print('paired preparation sources verified')
def barrier():
    import csv
    with (here.parents[2]/'research338/excess.csv').open() as fp:
        excess=[int(x) for k,x in csv.reader(fp) if int(k)==480]
    assert len(excess)==1
    eta=iv.exp(-R('.4608'))
    c=R('1.09')-4*R('.17')**2
    assert R('1.09')*25-5-16*R('.17')*eta>20
    f1=R('.007')/R('.6')+R('.034')/R('.36')
    assert iv.exp(R('1.5'))*(R('1.37')+f1)+R('6.2')*(8+1/(4*c))<62
    charge=(3*4*R('.17')*eta*R(excess[0])/10**36).b
    assert charge<R('.000001431')
    return charge
def static():
    import numpy as np
    sources()
    path=here/'opposite.npz'
    with np.load(path) as data:
        assert np.array_equal(data['j'],np.arange(256))
        assert data['lower'].shape==(256,)
        assert np.all(data['seed']=='1661248356857951099672423')
        assert len(set(data['sha']))==256
        assert all(len(s)==64 for s in data['sha'])
        assert np.all(data['lower']<0)
        v=sum(map(int,data['lower']))
        print('log lattice sum, hits, peak',v,int(data['hits'].sum()),float(data['mx'].max()))
    assert iv.exp(-R('7.70'))<R('.000453')
    base=(F('7.70')-F(v,2**44))*62/F('.95')/2**24/F('1.273')
    tail=F('2.559')**10*9**9/(10**10*8**9)
    print('price excluding tail, positive tail, sum',*map(float,(base,tail,base+tail)))
    print('SHA-256',sha256(path.read_bytes()).hexdigest())
    return base+tail
def transfer(r):
    tau=R('1.09')
    options=[]
    for key,s,c in prior.transport:
        q=tau*(R(s)/1000)*r*r
        tv=4*tau*5*(R(c)/10**6)*r
        options.append(((q+tv).b,key,q.b,tv.b))
    return min(options)
def quote(even,odd,kappa=None):
    u=static()
    r=prior.residual(even,odd)
    assert r>=0
    cost,key,q,tv=transfer(r)
    d=barrier()
    print('T4, cap base, shifted norm, quadratic part, absolute transfer, barrier',*map(float,(F(even),F(odd),key,r,q,tv,d)))
    extra=16*(R('.692')*R('.000017922201')+R('.000000332819'))
    assert R('.000429479')-R('.00029918933')+extra<R('.000334050')
    x=rr(u)+R('.000334050')+cost+d
    delta=(x/(1-iv.exp(-R('1.37')))).b
    js=(R('.799')*delta).b
    I=(R('3.415')*delta+prior.fee(R('.60'))).b
    print('A upper, B mixture JS, D_v',I,js,delta)
    if kappa is None:return I,js,delta
    assert F(kappa)>=0
    B=prior.line(rr(kappa)+js)
    print('B direction upper with external kappa',B)
    return I,js,delta,B
if __name__=='__main__':
    if len(sys.argv)==1:
        print('Hypothetical T4 inputs, integer 1e-9 units.')
        for e,o in [(0,0),(150000,0),(0,260000),(150000,150000),(150000,260000),(260000,260000)]:
            quote(e,o)
    else:
        assert len(sys.argv) in (3,4)
        print('Conditional on supplied T4 inputs, recorded tests and numerical assumptions.')
        quote(*sys.argv[1:])
