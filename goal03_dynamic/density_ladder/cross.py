"""Independent direct-column and subset checks for the file-free transfer."""
from standalone import Transfer,force,orbit
from drift import force as altforce
from fisher import root,Gradient,mult,rep
import lift_price as lp
from obstruction import record,read,F,Counter,prod
import sys
from collections import defaultdict
from math import comb,factorial as fac
def check_force():
    table,lookup=force()
    alt,_=altforce()
    for j in range(4):
        for l in range(1+j):
            d=alt[j,j-l]
            for (x,y,z),a in d.items():
                p=(x*64+y)*64+z
                assert table[j,l][p]*mult((x,y,z))==a
            assert len(d)==len({p for p,w in table[j,l].items()if w})
def check_words():
    # Check the actual polynomial on an independent family of words using
    # full generator columns. Include zero legs, pairs and generic triangles.
    c=lp.c
    scale=10**40
    test=Transfer(scale,14)
    base=Gradient(14)
    terms=Counter();coeff=Counter()
    for d in range(1,15):
        for v in [(),((0,0,1),(0,0,-1)),((1,1,0),(0,1,2),(-1,-2,-2))]:
            if d<len(v):continue
            x=c.enc(v)+bytes([61])*(d-len(v))
            x=c.canon(x)
            assert len(x)==d and not any(c.mom(x))
            coeff[x]+=1+len(v)
    for x,y in coeff.items():
        E=F(c.mul(x)*500**(1+len(x))*scale*y*y,c.orbit(x)*c.rate(x)*prod(c.q[i]for i in x))
        a=-((-E)//1)
        test.push(x,a);base.push(x,a,scale)
        terms[x]+=F(y)
        for u,b in c.column(x).items():
            terms[u]+=F(500*y*b,c.B*c.rate(x))
    d=test.price()
    assert F(d['gaussian_mean_abs'])>=abs(terms[b''])
    L=Counter()
    for x,t in terms.items():
        if x:L[len(x)]+=t*t*F(500**len(x)*c.mul(x),c.orbit(x)*prod(c.q[i]for i in x))
    for j,v in L.items():
        assert F(d['by_degree'][str(j)])**2>=v
    for n in range(1,15):
        for ell in range(1+min(n-1,3)):
            r=Counter()
            for key,w in base.tables[n-1][n-1-ell].items():
                x,y,z=rep(key)
                p=(x*64+y)*64+z
                if p in test.B[3,ell]:r[p]+=F(w,10**40)
            z=Counter({i:F(w,test.scale*test.shift*fac(n-1)*comb(n-1,ell))for i,w in test.bins[n][ell].items()})
            assert all(abs(r[i]-z[i])<F('1e-25')for i in set(r)|set(z))
    return dict(terms=len(coeff),outputs=len(terms),degrees=sorted(L),direct=d['direct'])
def projection():
    cols=lp.space()
    src=lp.inputs()
    t=Transfer(10**42,6)
    x=lp.verify(cols,lp.make(cols),src,read('density_ladder/weights'),lambda H,n,s:t.push(H,n))
    assert x==read('density_ladder/price')
    v=t.price()
    assert abs(F(v['direct'])-F(read('density_ladder/drift')['direct']))<=F('1e-15')
    return v
if __name__=='__main__':
    check_force()
    x=check_words()
    print(x,flush=True)
    y=projection()
    record('standalone_check',dict(test=x,full=y))
