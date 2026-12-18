"""Cost of a rare first-frame orientation discrepancy under the static Gaussian."""
from wick import *
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/weakdual/excess'))
import chaos
@lru_cache(None)
def static():
    rows=chaos.table()
    p=Counter()
    q=Counter()
    for (tag,k,l),n in rows.items():
        w=F(n,24)/prod(i+F('1.6') for i in tag)
        p[k]+=w
        q[l]+=w
    var=sum(p.values())
    assert var==sum(q.values())
    a=max(w/orbit_count(k) for k,w in p.items())
    b=max(w/orbit_count(k) for k,w in q.items())
    return var,a,b
def design():
    s,a,b=static()
    print('std, op',float(s)**.5,float(a/s)**.5,float(b/s)**.5,flush=True)
    p,q=[int(1000*float(x/s)**.5)+1 for x in (a,b)]
    assert F(p,1000)**2*s>=a and F(q,1000)**2*s>=b
    for n in (8,10,12,14):
        val=chaos.diagrams(n,(1000,p,q,p,1000))*s**(n//2)
        print(n,p,q,float(val),float(val)**(1/n),float(val*4*750/F('.00001'))**(1/n))
if __name__=='__main__':design()
