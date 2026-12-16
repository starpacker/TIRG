"""One independent tilted-static product event, fixed by freeze.md."""
from reuse import *
import hashlib,numpy as np
here=Path(__file__).resolve().parent

def guards():
    old.guards()
    assert iv.log(10000)<R('9.211')
    assert R('1.72')*(iv.exp(R('1.44'))+1)/2<5
    top=R(0)
    for j in range(1200):
        t=R(j+1)/200
        a=R(j)/200
        lw=R('.3')*t*t-a**4/24
        var=R('.0005')*(R('.187')*t**6-R('.2')*a**4+R('.36')*t*t)
        assert var>R('1e-100')
        s=iv.sqrt(var)
        ratio=iv.sqrt(1+s+var)*iv.exp(s/(2+2*s))
        e=R('.00025')*((R('3.31')*t*t+2)**2+(iv.sqrt(R('.187')*t**6+R('2.79')*t*t)+2)**2)
        drift=16*(e+230*(e+R('.00055'))**2+800*e*e)
        first=24+R('.72')*24**2
        top=max(top,iv.exp(lw)*(drift+first+16*16*R('9.211')*ratio)+5)
    assert top<5300
    # t>=6: e <= t^6, R <= 2(1+t^3), w t^12 decreases.
    assert iv.exp(R('.3')*36-R(6)**4/24)*10**5*6**12<1
    assert iv.exp(-R('8.25'))<R('.00028')
    print('global statistic bound',top.b)

def summary():
    for row in (here/'freeze.sha256').read_text('ascii').splitlines():
        sha,name=row.split()
        assert hashlib.sha256((here/name).read_bytes()).hexdigest()==sha
    with np.load(here/'pairs.npz') as raw:
        v=raw['lo']
        assert v.shape==(2048,2) and v.dtype==np.int64
        A,B=[sum(map(int,i)) for i in v.T]
        print('diagnostics',raw['stats'].mean(0))
    z=33*2**46
    assert A<z<B
    theta=R(z-A)/(B-A)
    print('test endpoints, certified ratio',A,B,theta.b)
    return theta

def price():
    heat,E,u,r,raw=stats()
    rows=list(csv.reader(open(base/'vector/even_sharp.csv')))[1:]
    heat=R(rows[48][5])-R('.24')*R(rows[48][7])
    return combine(heat,E,u,r,raw,summary(),R('.72'),230,800,140,16,R('9.211'),R(0))

if __name__=='__main__':
    guards()
    direction(price())

