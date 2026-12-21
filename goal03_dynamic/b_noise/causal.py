"""Causal four-edge B readout bound via five exact added squares.
Run at the repository root. No data arrays, simulation or SDP solver.
"""
from fractions import Fraction as F
from pathlib import Path
import json

here = Path(__file__).resolve().parent
prior = json.loads((here.parent/'paired_caps/narrow.json').read_bytes())
L, D, T, V = map(F, prior['ou_clean'])
sensors = sum(map(F, prior['sensor']))
assert len(prior['sensor']) == 3 and 0 < L < 1 and min(D,T,V) > 0
assert __debug__

# For parity p under simultaneous arrow swap and edge reflection:
# (u, p reverse(u), r, p reverse(r)), with u of length 4 and r of length 2.
# This is a choice of dual vectors only. The physical law need not be reversible.
certificate = [
 (-1,-417121144,-603022020,-626062005,-464082971,-397316609,-140284325),
 (1,-13058146,215962779,-31746408,-260767316,355265226,-287707136),
 (-1,34454197,118327812,-209030386,114155464,134091584,-435645878),
 (1,-114438161,-170416871,-151038693,-95059907,188023841,212272922),
 (-1,296798847,37304714,-43517783,-52279858,-228177716,-29446056)
]
def up(t):
    y = -((-t*10**23)//1)
    return f'{y//10**23}.{y%10**23:023d}'

def certify(R, cert=certificate):
    assert R > 0
    rows = [[F(1,2)]*8+[R/(2*L)]*4]
    for p,*nums in cert:
        assert len(nums)==6 and abs(p)==1
        u,r = nums[:4],nums[4:]
        v = u+[p*x for x in u[::-1]]+r+[p*x for x in r[::-1]]
        rows.append([F(x,10**9) for x in v])
    def dot(i,j):
        return sum(v[i]*v[j] for v in rows)
    J = range(4)
    diag = sum(dot(i,i) for i in range(12))
    free = dict(
        forward_backward=[sum(2*dot(i,4+i+d) for i in range(4-d)) for d in J],
        forward_error=[sum(2*dot(i,8+i+d) for i in range(4-d)) for d in J],
        backward_error=[sum(2*dot(4+i+d,8+i) for i in range(4-d)) for d in J],
        error_error=[sum(2*dot(8+i,8+i+d) for i in range(4-d)) for d in range(1,4)])
    # Absolute values only after collecting equal lags. Sigma <= 1 by CS.
    charge = sum(abs(z) for col in free.values() for z in col)
    clean = (2*L)**2*(diag+charge)/16
    M = clean+sensors
    assert M < F(prior['M2'])
    return dict(per_edge_direction=up(L),per_edge_remainder=up(R),
                normalized_diagonal=up(diag),absolute_offdiag=up(charge),
                clean=up(clean),sensor=up(sensors),M2=up(M),
                relative_to_narrow=up(M/F(prior['M2'])))

if __name__=='__main__':
    print(json.dumps(certify(D+T+V),indent=1))
