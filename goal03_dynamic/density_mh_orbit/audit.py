"""Independent sparse quartic and accepted-count covariance audit."""
from control import *
from combine import combine
from collections import defaultdict
def audit():
    table=combine()
    # Derivative norm via one copy of every unordered quartic with multinomial weight.
    values=Counter();ranks={k:i for i,k in enumerate(K)}
    f=lambda x,y:-9*dot(x,y) if add(x,y)in modes else 0
    def sub(x,y):
        return tag(x,y,add(x,y))
    pairs=0
    D=lcm(*set(modes.values()))
    for r,s in product(K,repeat=2):
        if r>s:continue
        t=add(r,s)
        for p in K:
            if p<s:continue
            q=neg(add(t,p))
            if q not in modes or q<p:continue
            if tag(r,s,p,q):continue
            W=Counter()
            for i,j,k in ((s,p,q),(p,s,q),(q,s,p)):
                if f(r,i)*f(j,k):W[sub(r,i)]+=f(r,i)*f(j,k)
            if not W:continue
            pairs+=1
            h=len(set(permutations((r,s,p,q))))
            den=modes[r]*modes[s]*modes[p]*modes[q]
            for m,y in W.items():values[m]+=64*h*y*y*(D**4//den)
    for m,k in enumerate(('0','a','d','ad','c','ac','dc')):
        d=F(values[m],D**4*50**4)
        if k in table['entries']:assert table['entries'][k]['fourth_der2']==fmt(d)
        else:assert not d
    # Ordered triples reduced to one unordered word with all endpoint placements.
    # Direct covariance from the Gaussian polynomial at two accepted moves.
    n=2
    z=Counter();triples=0
    for i,p in product(K,repeat=2):
        if i>p:continue
        q=neg(add(i,p))
        if q not in modes or q<p:continue
        d=sum(k not in B for k in (i,p,q))
        if d==0:continue
        words=set(permutations((i,p,q)))
        triples+=1
        for u in words:
            m=-9*dot(u[1],u[2])
            if not m:continue
            for o in permutations(range(3)):
                v=[u[t]for t in o]
                w=-9*dot(v[1],v[2])
                if not w:continue
                for t,s,a,b,c,e in product(range(2),repeat=6):
                    A=[t+a,t+b,t+b];B1=[s+c,s+e,s+e]
                    k=1
                    for j in range(3):
                        q0=modes[v[j]];lag=abs(B1[j]-A[o[j]])
                        k*=(1000-q0)**lag*1000**(n-lag)*(D//q0)
                    z[d]+=m*w*k*(1 if a==c else -1)
    x={d:F(z[d],4*50**2*1000**(n*3)*D**3) for d in (1,2,3)}
    x[1]+=2*(tau**2/200)**2*(1-F(999,1000)**n)
    ms=estimate()['masks'][str(n)]
    assert ms['J']=={str(k):fmt(root(u))for k,u in x.items()}
    return dict(unordered_quartics=pairs,unordered_nondirect_triples=triples,masks2=ms)
if __name__=='__main__':
    data=audit()
    print(json.dumps(data,indent=1))
    out=here/'audit.json'
    if '--write' in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
