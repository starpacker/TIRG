"""Conditional binary64 margins for raw/assign, independent of post-third stages."""
from rational import *
from mass import base,paths,groups,assign,code,np
from vertex import coord,energy
from hashlib import sha256
from pathlib import Path
import sys
@cache
def gauss():
    N=f.Nodes(10)
    # The shifted degree-ten polynomial has one simple root in each bracket.
    def P(x):
        a,b=F(1),2*x-1
        for j in range(2,11):a,b=b,((2*j-1)*(2*x-1)*b-(j-1)*a)/j
        return b
    assert min(N.u)>.013 and max(N.u)<.987
    for t in N.u:
        a=F(float(t));d=F(1,10**15)
        assert P(a-d)*P(a+d)<0
    assert min(np.diff(N.u))>.01
    return N
def drift():
    c=F('.824')
    v=sum(F(500,u) for u in energy.values())
    a0=-c-c**3/6+sum((F('.02')*(F(u,500)-F('2.974'))-F('.412'))*500/u for u in energy.values())
    a1=F('1.974')-c*c/2-v/2
    error=max(abs(F(float(b))/a-1)for a,b in [(a0,f.bias),(a1,f.lin)])
    assert error<F('1e-10')
    for j in range(-9,10):
        x=abs(F(float(-.412-.18*j))/(F('-.412')-F('.18')*j)-1)
        assert x<F('1e-13')
    return dec(error)
def cache_info():
    table={}
    for E,s in groups().items():
        name=code(E)
        info=json.loads(paths(E)[1].read_bytes())
        prefix=base/name
        h=sha256();total=0
        for l in range(info['parts']):
            p=prefix/(str(l)+'.raw')
            assert p.stat().st_size%16==0
            total+=p.stat().st_size//16
            with p.open('rb')as reader:
                while b:=reader.read(1024*1024):h.update(b)
        assert total==info['links']
        raw=(prefix/'vals.json').read_bytes()
        vals=[(a,b,tuple(v))for a,b,v in json.loads(raw)]
        assert max(abs(v)for a,b,t in vals for v in t)<=250000
        M,_=assign(E,s,vals,gauss())
        dst=sha256()
        for k in sorted(M):dst.update(np.ascontiguousarray(M[k],dtype='<f8').tobytes())
        table[name]=dict(raw=h.hexdigest(),links=total,vals=sha256(raw).hexdigest(),assign=dst.hexdigest())
    assert sum(x['links']for x in table.values())==41976637
    return table
def runall():
    gauss()
    # Absolute path sum before the pre-D3 sign combinations.
    data=mk(True)
    price={k:charge(x)for k,x in data.items()if k.endswith('mass')}
    eps=F(1,10**8)
    raw=F('1e-10')
    u=F(1,2**53)
    arith=(1+raw)**2*(1+9_000_000*u/(1-9_000_000*u))-1
    cell=F(2000)*u*64+F(16*2**31,fac(31))
    assert arith<F('2e-9') and cell<F('2e-11')
    assert (1+arith)*(1+F('2e-9'))-1<eps
    # Lagrange interpolation of point errors on a partial x-cell costs at most 10;
    # the final lag norm uses Gauss isometry. The OU leg has no partial x-cell.
    charges={k:dec(F(t['total'])*eps*(1 if k.startswith('OU')else 10))for k,t in price.items()}
    return dict(bias_relative=drift(),path_margin=str(eps),absolute=price,
                cost=charges,total=dec(sum(map(F,charges.values()))),keys=cache_info())
if __name__=='__main__':print(json.dumps(runall(),indent=1))
