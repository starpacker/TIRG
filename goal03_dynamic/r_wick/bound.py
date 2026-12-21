"""Contract R*^2 three times. Keep the three connecting edge momenta tied."""
from basis import *
from itertools import product
from bins import card
doc=json.loads((here/'profiles.json').read_bytes())
assert doc['grid']==U
D=doc['profiles']
@cache
def row(n,a,r):
    key=f'{n}{a}{min(r,a-r)}'
    return {int(p):tuple(pair) for p,pair in D[key].items()}

@cache
def square(n,m,k):
    a,b=n-k,m-k
    d=a+b
    x,y=row(n,a,0),row(m,b,0)
    L=x.keys()&y.keys()
    if not L:return F(),[F()]*(d//2+1)
    # card(P) counts signed permutations. Entries per momentum in units of
    # 1/(48 * U * multinomial), including all repeated-mode multiplicities.
    factor=F(comb(a+b,a),(48*U)**2)
    products={p:x[p][0]*y[p][0] for p in L}
    total=sum(card(p)*v for p,v in products.items())
    ans=[]
    for z in range(d//2+1):
        peak=0
        for r in range(max(0,z-b),min(a,z)+1):
            t=z-r
            h,g=row(n,a,r),row(m,b,t)
            if (r==0 and t==b) or (r==a and t==0):
                peak+=max(products.values())
            else:
                peak+=sum(card(p)*min(h[p][0]*y[p][0]*comb(b,t),
                                      x[p][0]*comb(a,r)*g[p][0],
                                      h[p][1]*g[p][1]) for p in L)
        assert peak<=comb(d,z)*total
        ans.append(up(factor*peak/comb(d,z)))
    assert ans[0]==up(factor*total)
    return ans[0],ans

def run():
    c=[F() for _ in range(11)]
    t=[[F() for j in range(i//2+1)] for i in range(11)]
    for n,m in product(range(6),repeat=2):
        for k in range(min(n,m)+1):
            d=n+m-2*k
            z,y=square(n,m,k)
            c[d]+=z
            for j,u in enumerate(y):t[d][j]+=u
    raw=improved=empty=F()
    groups=0
    for x,y,z in product(range(11),repeat=3):
        d,e,f=x+z,x+y,y+z
        if max(d,e,f)>10:continue
        mult=up(comb(d,x)*comb(e,x)*comb(f,y))
        old=mult*c[d]*c[e]*c[f]
        new=mult*min(t[d][min(x,z)]*c[e]*c[f],
                     t[e][min(x,y)]*c[d]*c[f],
                     t[f][min(y,z)]*c[d]*c[e])
        assert new<=old
        raw+=old;improved+=new
        if min(x,y,z)==0:empty+=new
        groups+=1
    assert improved<raw<F('.000832')
    return dict(moment2=out(c[0]),moment4=out(sum(x*x for x in c)),
                square_norms=[out(x) for x in c],partial_peak=[[out(x) for x in a] for a in t],
                triples=groups,moment6_scalar=out(raw),no_cycle=out(empty),moment6=out(improved))
if __name__=='__main__':print(json.dumps(run(),indent=1))
