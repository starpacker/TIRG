"""Preserve the Gaussian cross with the linear displacement."""
from tight import *
def gaussian():
    table={(0,0):{0:bias**2},(1,0):{0:lin**2*F(sum(v.values()),den)},
           (1,1):{i:lin**2*F(x,den) for i,x in v.items()}}
    b=[Counter() for _ in range(3)]
    for i,x in v.items():
        for j,y in v.items():
            if i+j in index:
                z=(5*(index[i]+index[j]-index[i+j])-206)**2*x*y
                b[0][0]+=z
                b[1][i]+=z
                b[2][i+j]+=z
    for s,t in enumerate(b):table[2,s]={k:F(y,500**2*den**2) for k,y in t.items()}
    cubic={i:sum(vv.get(i-k,0)*t for k,t in v.items()) for i in index}
    table[3,3]={k:F(y,36*den**3) for k,y in cubic.items()}
    table[3,0]={0:sum(table[3,3].values())}
    for s in [1,2]:
        table[3,s]={k:F(y*cut[3-s][k],36*den**3) for k,y in Z[s].items()}
    costs=comparison()
    assert all(sum(d.values())*fac(n)==costs[n] for (n,m),d in table.items())
    return table
def mass(j,tab,g):
    a=[F()]*(7-j)
    for m,n in product(range(4-j),range(4)):
        for h in range(min(m,n)+1):
            x=tab[m,m-h]
            y=g[n,n-h]
            d=sum(q*y[k] for k,q in x.items() if k in y)
            a[m+n-2*h]+=comb(m,h)*comb(n,h)*fac(h)*root(d)
    return sum(fac(i)*v*v for i,v in enumerate(a))
def price(j,t,g):
    tab=bins(j,F(1),t,lambda x:x)
    A=mass(j,tab,g)
    h=limit(2*j,t)
    return dict(j=j,t=str(t),A=text(A),upper_p=text(h),cost=text(root(A*h)))
def run():
    g=gaussian()
    return {j:min((price(j,F(t),g) for t in [0,1,2,5,10]),key=lambda x:F(x['cost'])) for j in [1,2]}
if __name__=='__main__':print(json.dumps(run(),indent=1))
