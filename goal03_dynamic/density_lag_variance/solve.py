"""Power-valued OU Poisson equation, one exact physical correction."""
from pathlib import Path
folder=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(folder.parent/'density_phase_variance'))
import main as old
import scalar
from power import *
from scalar import m
from itertools import combinations
import struct
def poisson(W):
    # Cumulative ordinary coefficients. OU rate 2 n q and complex trace 2 n^2.
    r=Counter(W.data)
    base=Counter()
    for n in range(max(map(sum,r)),0,-1):
        for k,v in list(r.items()):
            if sum(k)!=n:continue
            b=v/(2*sum(i*y for i,y in zip(k,q)))
            base[k]=b
            for j,mult in enumerate(k):
                if mult:
                    z=tuple(i-int(j==t) for t,i in enumerate(k))
                    r[z]+=2*mult**2*b
    assert r[0,0,0]==W.gaussian()
    return base
def drift(W):
    out=Counter()
    for k,v in poisson(W).items():
        legs=tuple(t for z,n in zip(axes,k) for t in (z,m.neg(z))*n)
        for i,p in enumerate(legs):
            b=m.defect(p,1)
            for t in legs[i+1:]+legs[:i]:b=scalar.move(b,t)
            for H,y in b.items():out[H]+=y*v
    return out
ids={k:i for i,k in enumerate(m.K)}
modes=tuple(ids)
acts=[]
for perm,signed in product(permutations(range(3)),product((1,-1),repeat=3)):
    acts.append(bytes(ids[tuple(b*k[j]for j,b in zip(perm,signed))]for k in ids)+bytes(256-len(ids)))
assert len(acts)==len(set(acts))==48
def orbit_mass(data):
    combined=Counter()
    count={}
    for word,v in data.items():
        if not word:continue
        assert all(sum(p[j] for p in word)==0 for j in range(3))
        z=bytes(ids[k]for k in word)
        orbit={bytes(sorted(z.translate(op))) for op in acts}
        rep=min(orbit)
        combined[rep]+=v
        count[rep]=len(orbit)
    variance=Counter()
    for H,val in combined.items():
        term=val**2*prod(fac(i)for i in Counter(H).values())/(count[H]*prod(q0 for q0 in (m.q[modes[i]] for i in H)))
        variance[len(H)]+=ceil(term*10**42)
    sq=R(sum(variance.values()),10**42)
    return sq,len(combined)
def action(W):
    z=drift(W)
    sq,n=orbit_mass(z)
    return {'source_terms':len(z),'orbits':n,'gaussian':out(W.gaussian()),
            'shift':m.fmt(z[()]),'penalty':out(sig*root(sq)),
            'direct':out(W.upper()),'corrected':out(W.gaussian()+z[()]+sig*root(sq))}
def report():
    # Upper-enclose integrated OU factors by nonnegative coefficients.
    L=J(2*alpha)
    B=J(2*beta)
    E=(exp(2*alpha*h)[1]-exp(2*beta*h)[0])/(2*(beta-alpha))
    E0=(exp(2*alpha*h)[0]-exp(2*beta*h)[1])/(2*(beta-alpha))
    assert 0<E0<=E<B
    w=L*g+(B-E0)*C.gaussian()*H+E*C*H
    outp={}
    for key,row in [('weighted',w),('P',g),('H',H),('VC',V*C)]:
        outp[key]=action(row);print(key,outp[key],flush=True)
    return outp
if __name__=='__main__':
    t=report()
    p=folder/'power.json'
    if '--write' in sys.argv:
        with p.open('x')as fp:json.dump(t,fp,indent=1);fp.write('\n')
    else:assert json.loads(p.read_bytes())==t
