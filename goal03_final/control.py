"""Exact finite enumeration of the product extension and its two kernels."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import zipfile
from math import prod

root = Path(__file__).resolve().parents[1]


def archive():
    digest = lambda b: hashlib.sha256(b).hexdigest()
    pkg = root/'archive/TIRG_Phase03_Fixed_Drive_Closeout.zip'
    assert digest(pkg.read_bytes()) == '671cedd1f360276f5bd73b2e9a1c44dde0cd1d4e84351922678258805f4c9397'
    assert digest((root/'TIRG_ROADMAP.md').read_bytes()) == '4afa4cf707ed823a4f36baf21d9855e16069594067ac223305259613225467a9'
    with zipfile.ZipFile(pkg) as z:
        prefix = 'refresh_audit/direction_bridge/'
        signed = {n:d for d,n in (r.split() for r in z.read(prefix+'SPLIT_FIELD_SHA256').decode().splitlines())}
        assert len(signed)==23 and all(digest(z.read(n))==d for n,d in signed.items())
        assert not json.loads(z.read('CONFIG_PARITY_LONG_BURN_FOLLOWUP.json'))['confirmation_opened']
        names = ('src/bounded_finite_drive.py','src/direction_affine_field.py','src/parity_reference.py')
        b, y, p = (z.read(n).decode() for n in names)
        assert all(s in b for s in ('drive=rng.choice([-g,g],size=M)','y=X+d*b+np.sqrt(2*d)*nz',
                                    'e=y-X-d*b; er=X-y-d*by','np.where(t[:,None,None,None],by,b)'))
        assert 'eps=np.sqrt(var/2)' in y and 'np.minimum(0,H-Hy+r0-f0)' in p
        return {n:digest(z.read(n)) for n in names}


def finite():
    # Each clean record has a normalized, strictly positive four-output emission.
    G = [[F(a,10) for a in row] for row in ((1,4,2,3),(3,1,5,1),(2,3,2,3))]
    law = [F(1,4),F(1,4),F(1,2)]
    rev = [1,0,3,2]
    states = list(product(range(3),repeat=2))
    prior = [law[i]*law[j] for i,j in states]
    corr = [F(0)]*17
    amounts = [F(0)]*5
    c = [F(1),F(-16,3),F(16,3)]
    for y in range(4):
        w = [(G[i][y]+G[j][rev[y]])/2 for i,j in states]
        H = [(G[i][y]-G[j][rev[y]])/(G[i][y]+G[j][rev[y]]) for i,j in states]
        u = [w[i]*prior[i] for i in range(9)]
        a = sum(u)
        x = sum(i*j for i,j in zip(u,H))/a
        P = sum(l*r[y] for l,r in zip(law,G))
        Q = sum(l*r[rev[y]] for l,r in zip(law,G))
        assert a*(1+x)==P and a*(1-x)==Q
        assert all(H[i]==-(G[k][rev[y]]-G[j][y])/(G[k][rev[y]]+G[j][y])
                   for i,(j,k) in enumerate(states))
        def row(i,mh):
            r = [min(F(1),w[j]/w[i])*prior[j] if mh else u[j] for j in range(9)]
            r[i] += 1-sum(r)
            return r
        for mh in (True,False):
            K = [row(i,mh) for i in range(9)]
            for i,j in product(range(9),repeat=2):
                assert u[i]*K[i][j]==u[j]*K[j][i] and K[i][j]>0
        f = [F(1,100),-F(1,100),-F(3,100),F(3,100)][y]
        z = [h-f for h in H]
        r = z[:]
        rows = []
        for k in range(17):
            corr[k] += sum(b*g*d for b,g,d in zip(u,r,z))
            rows.append(z)
            z = [sum(l*g for l,g in zip(row,z)) for row in K]
        lf = 2*a*(2*f*x-f*f)
        amounts[0] += lf
        amounts[4] += a*x**4
        for i in range(9):
            # Conditional copies share y AND i. Sum over the 3 powers per copy.
            V = f+sum(b*g[i] for b,g in zip(c,rows))
            assert V==x+sum(b*(1-a)**j for j,b in enumerate(c))*(H[i]-x)
            fourth = sum(prod(c[k]*(f+rows[k][i]) for k in indices)
                         for indices in product(range(3),repeat=4))
            assert fourth==V**4
            amounts[1] += u[i]*(V-f)**2
            amounts[2] += u[i]*V**2
            amounts[3] += u[i]*fourth
    assert amounts[0]+2*amounts[1]==2*amounts[2]
    assert amounts[3]>amounts[4]
    assert amounts[1]==sum(c[i]*c[j]*corr[i+j] for i,j in product(range(3),repeat=2))
    return dict(zip(('Lf','residual','EV2','EV4_shared','Ex4_movie_only'),map(str,amounts)))


def symmetry():
    A = [(1,0,0),(1,1,0),(1,2,0)]
    B = A[:2]+[(-2,-1,0)]
    assert tuple(i+j-2*k for i,j,k in zip(A[0],A[2],A[1]))==(0,)*3
    assert tuple(map(sum,zip(*B)))==(0,)*3
    signs = lambda arr: [-1 if k[0]%2==0 else 1 for k in arr]
    assert signs(A)==[1]*3 and signs(B)==[1,1,-1]
    # Passive accepted pair = min of oriented fluxes, diagonal complement.
    mass = [F(1,3),F(2,3)]
    prop = [[F(1,4),F(3,4)],[F(1,4),F(3,4)]]
    flow = min(mass[0]*prop[0][1],mass[1]*prop[1][0])
    assert flow<mass[0]*prop[0][1]
    P = [[1-flow/mass[i] if i==j else flow/mass[i] for j in range(2)] for i in range(2)]
    for t in product(range(2),repeat=5):
        prob = lambda r:mass[r[0]]*prod(P[i][j] for i,j in zip(r,r[1:]))
        assert prob(t)==prob(t[::-1])
    return [signs(A),signs(B)]


if __name__=='__main__':
    assert __debug__
    print(json.dumps(dict(archive_code=archive(), sign=symmetry(), rational_control=finite()),indent=2))
