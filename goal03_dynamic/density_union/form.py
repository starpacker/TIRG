"""Joint displacement and error, with the full mixed term in the same M metric."""
import sys
from pathlib import Path
localdir=Path(__file__).resolve().parent
sys.path.insert(0,str(localdir.parent/'density_spectrum'))
from weight import *
read=s.read
def interval(x,d=0):return [fmt(-(-x+d)-F(1,10**22)),fmt(x+d)]
def diag(r):
    lam=F(r,500)
    assert lam!=144
    return (lam-144+alpha*lam if lam>144 else lam-144)
def cross(items,grid):
    return (sum(F(v,grid)/diag(r) for r,v,_ in items),
            sum(F(d,grid)/abs(diag(r)) for r,_,d in items))
def direct():
    src=read('density_union/join')
    mixed=read('density_spectrum/match')
    assert F(src['alpha'])==alpha
    C,Rc=[F(i,src['unit'])for i in src['center']]
    co,er=cross(src['cross'],src['unit'])
    mx,dm=cross(mixed['mixed'],mixed['unit'])
    z=read('density_reprice/cross')
    assert z['grid']==10**18
    qv=[F(v,z['grid']**2)/diag(r)for r,n,v in z['histogram']]
    a=sum(qv)
    cols=read('density_spectrum/columns')
    rates=bills()
    h1,h2,de=[sum(x)for x in zip(*rates.values())]
    root0=root(F(s.meta['entries']))/Q
    root1=root(F(s.meta['norm2']))/(P*Q)
    dA=root0*root(sum(map(abs,qv)))+root1*root(F(z['rows']))
    dZ=root0*root(h2-h1+de)+root1*root(F(sum(cols['size'])))
    return dict(gA=C,gA_error=Rc,RA=co,RA_error=er,AZ=mx,AZ_error=dm,
        AA=a,ZZ=h2+h1,ZZ_error=de,dA=dA,dZ=dZ)
def values(d,use='A9T'):
    v=read('density_union/inverse')
    table=v['table']
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    def bil(i,j):return F(v['patch'].get(i+j,v['patch'].get(j+i)),v['scale'])
    def inv(y,z):return sum(bil(i,j)for i in y for j in z)
    def rad(y):
        return root(1/floor)*(sum(F(table[i]['residual'])for i in y)
        +('A'in y)*d['dA']+('9'in y)*d['dZ'])
    U='A'in use;V='9'in use
    keys=(['A']if U else [])+(['9','10']if V else [])
    p=inv('R','R')
    q=inv(keys,keys)
    v0=inv('R',keys)
    rp,rq=rad('R'),rad(keys)
    ri=rp*root(q)+rq*root(p)+rp*rq
    C=F(read('density_adjoint4/fixed')['direct'])+(root(p)+rp)**2
    B=U*d['AA']+V*(d['ZZ']+d['ZZ_error'])+2*U*V*(d['AZ']+d['AZ_error'])+(root(q)+rq)**2
    mixed=U*d['RA']+v0
    rem=U*d['RA_error']+ri
    x=U*d['gA']+mixed/(2*k)
    dx=U*d['gA_error']+rem/(2*k)
    radius=root(B*C)/(2*k)+dx
    return dict(adjoint=fmt(C),target=fmt(B),mixed=interval(mixed,rem),
        shift=interval(x,dx),radius=fmt(radius),interval=interval(x,radius))
def statement():
    d=direct()
    out={u:values(d,u)for u in ('A','9T','A9T')}
    return dict(direct={x:interval(z)for x,z in d.items()},cases=out)
if __name__=='__main__':print(json.dumps(statement(),indent=1))
