"""Sum the passive equal-degree block after the first vertex; retain its full coupling."""
from exitbound import *
from itertools import product
def relative():
    d=defaultdict(lambda:[F(0) for _ in range(3)])
    for i,j in product(modes,repeat=2):
        v=q[i]+q[j]
        u=s[i]*s[j]
        b=d[add(i,j)]
        b[0]+=u/v
        b[1]+=u
        b[2]+=u*v
    return max((root(a*c)-b)/8 for a,b,c in d.values())
z=relative()
assert 36*z<1
print('pair cost',float(z), 'all through rank 19 contractive')
@lru_cache(None)
def off(n):
    # Exact functional test guarding loss of passive diagonal contractions.
    u=vertex(n)
    assert u[n,0]==delta*n+(3*ff(n,2)*t3[1] if n>=2 else 0)
    assert step(n,0)[n,0]==u[n,0]+F(167,2)*n
    return {k:v for k,v in u.items() if k!=(n,0)}
assert leg_norm((a,b,b))**2>=2*s[a]*s[b]**2
assert leg_norm((c,))**2>=s[c]
assert source((a,b,b),0)[3,0]>=(q[a]+2*q[b]+3*delta)*leg_norm((a,b,b))
assert source((c,),0)[3,0]==one(c)[0]
if __name__=="__main__":
    for cap in [12,14,16,18,19]:
        for d in [10,12,16,20,25]:
            r=enumerate_paths(cap,stop=d,operator=off)
            print('cap',cap,'depth',d,'tail units of 1e-14',-(-r*10**14//1),flush=True)
if __name__=="__main__":
    assert enumerate_paths(16,stop=10,operator=off)<F(882,10**9)
    assert enumerate_paths(19,stop=16,operator=off)<F(139,10**11)
    assert enumerate_paths(19,stop=25,operator=off)<F(122,10**11)
    print("PASS original h=1/250 after equal-degree resummation (not sign)")
