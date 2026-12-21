"""Independent exact test on an elementary real field. No simulated observables."""
from reprice import *
import sweep
from itertools import combinations,permutations
from math import ceil

def elementary():
    # g1 = Z1 + Z0 Z1 - :Z0^2: Z1 + Z2 Z_-1 :Z0^2: /3
    # Z0 is real standard Gaussian. Z1 and Z2 are independent circular normals.
    coeff={(1,):F(1),(0,1):F(1),(0,0,1):F(-1),(-1,0,0,2):F(1,3)}
    mono=Counter()
    bins={n:[Counter()for _ in range(n+1)]for n in range(1,5)}
    tab={f'0_{n}':[[] for _ in range(n+1)]for n in range(5)}
    scale=sweep.L
    for w,x in coeff.items():
        n=len(w)
        words=set(permutations(w))
        for u in words:
            mass=(x/len(words))**2
            for l in range(n+1):
                f=sum(u[:l])
                z=ceil(mass*scale)
                bins[n][l][0,0,f]+=z
                for axis,k in ((0,abs(f)),(2,abs(f-1))):
                    tab[f'0_{n}'][l].append((axis,0,k,2*z))
        for l in range(w.count(0)//2+1):
            r=list(w)
            for _ in range(2*l):r.remove(0)
            mono[tuple(sorted(r))]+=x*(-1)**l*F(comb(w.count(0),2*l)*fac(2*l),2**l*fac(l))
    def plain(p):
        z=Counter({():F(1)})
        for j in range(p):
            y=Counter()
            for w,a in mono.items():
                r=w if j<p//2 else tuple(-v for v in w)
                for u,b in z.items():y[tuple(sorted(u+r))]+=a*b
            z=y
        value=F(0)
        for w,a in z.items():
            t=w.count(0)
            if t%2 or any(w.count(i)!=w.count(-i)for i in (1,2)):continue
            value+=a*fac(t)*fac(w.count(1))*fac(w.count(2))/(2**(t//2)*fac(t//2))
        return value
    exact={j:plain(j)for j in range(2,13,2)}
    mats=sweep.bound((0,0,1),bins)
    for j,z in exact.items():assert 0<z<=mats[j]**j
    assert exact[2]==F(38,9)
    assert mats[2]-root(exact[2])<F('1e-20')
    v,n=raw(dict(counts=[1]+[2]*10,grid=scale,blocks=tab))
    variance=sum(v[1,k]for k in n)
    vtrue=4*(exact[4]-exact[2]**2)
    assert 0<vtrue<=variance
    H={len(w):x*x*fac(w.count(0))for w,x in coeff.items()}
    y=fourth(H)
    assert exact[4]<=y**4
    return dict(exact={k:str(x)for k,x in exact.items()},upper={k:up(mats[k])for k in exact},
              variance=str(vtrue),variance_upper=up(variance),fourth_upper=up(y))
def verify():
    y=read('density_multiplier_t/checked')
    assert len(y['pieces'])==84
    for i,row in enumerate(y['units']):
        for j,z in enumerate(row):
            assert F(z)==sum(F(x[i]) for (a,e,l),x in y['pieces']if a==pr.K[j])
    assert y['result']==price(y)
    return elementary()
if __name__=='__main__':
    d=verify()
    print(json.dumps(d,indent=1))
    record('audit',d)
