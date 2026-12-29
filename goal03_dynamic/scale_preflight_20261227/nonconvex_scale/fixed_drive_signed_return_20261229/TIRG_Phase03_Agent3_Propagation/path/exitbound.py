"""Fully coupled Dyson and first-exit bounds, including the true stationary start."""
from bound import *
@lru_cache(None)
def vertex(n):
    return step(n,0,False)
@lru_cache(None)
def hc(legs,n):
    r=Counter(legs)
    # integer thresholds are not summed across shells before minimisation
    return min(root(F(prod(factorial(p*b) for b in r.values()))*prod(s[l] for l in legs)**p,2*p)
                *root(rho*F(p+1,p-1)**n) for p in range(2,25))
def original(k):
    return ((c,),(a,b,b)) if k==0 else ((a,b,b),(c,))
def enumerate_paths(N=100,h=F(1,250),stop=25,display=False,operator=vertex):
    fee=timeprice(h)
    total=F(0)
    start=[]
    for k in range(2):
        x,y=original(k)
        src=source(x,sum(q[i]+delta for i in x))
        # First vertex includes the diagonal -delta*n which was removed above.
        src[len(x),0]+=len(x)*delta*leg_norm(x)
        start.append({k2:up(v)for k2,v in src.items()if v and k2[0]})
    for d in range(1,stop+1):
        ends=[F(0)]*3
        for k in range(2):
            x,y=original(k)
            z=defaultdict(F)
            for (n,j),v in start[k].items():
                if n>N or d==stop:
                    ends[j]+=v*hc(y,n)
                else:
                    for (m,l),u in operator(n).items():
                        if m!=0 and l+j<=2:z[m,j+l]+=up(v*u)
            start[k]=z
        value=h**d/factorial(d)*sum(v*t for v,t in zip(ends,fee))
        total+=value
        if display:print('exit',d,float(value),flush=True)
    return total
if __name__=='__main__':
    for d in [8,10,12,16,20,24,28,32]:
        r=enumerate_paths(stop=d)
        print('depth',d,'tail units of 1e-14',-(-r*10**14//1),flush=True)
    for N in [4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,36,40]:
        r=enumerate_paths(N,stop=25)
        print('cap',N,'depth 25 tail units of 1e-14',-(-r*10**14//1),flush=True)
    assert enumerate_paths(stop=10)<F(15,10**6)
    assert enumerate_paths(stop=16)<F(61,10**9)
    assert enumerate_paths(stop=32)<F(75,10**12)
    assert enumerate_paths(14,stop=25)<F(165,10**8)
    print("PASS original h=1/250 propagation remainder (not sign)")
