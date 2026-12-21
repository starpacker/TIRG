"""Check both exact squares via all 144 ordered inner products."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import causal as c
assert __debug__ and c.here==Path(__file__).resolve().parent
vectors=[
 (-1,-432270319,-588169403,-605246168,-467231020,-325935957,-114098240),
 (1,-11109320,199815170,-25097440,-236021910,307235174,-250019318),
 (-1,-43582896,-106978661,195538534,-100688847,-101042513,380291228),
 (-1,-269163971,-17544127,41992692,50713769,231785164,17637754),
 (1,105275006,150583457,133679412,88370870,-177865511,-199743314),
]

def bound(L,R,sensor,certificate):
    # Work in original units, incl. 1/4 boundary normalization.
    labels=list(product('ABR',range(4)))
    rows=[{(k,i):(R if k=='R' else L)/4 for k,i in labels}]
    for p,a,b,d,e,f,g in certificate:
        r=dict(zip(labels,[a,b,d,e,p*e,p*d,p*b,p*a,f,g,p*g,p*f],strict=True))
        rows.append({k:v*(2*L)/(4*10**9) for k,v in r.items()})
    diag=F()
    cross=defaultdict(F)
    counts=defaultdict(int)
    for u,v in product(labels,repeat=2):
        # HH' is symmetric. In lag zero put A,B,R in fixed lexicographic order.
        i,j=sorted([u,v],key=lambda x:(x[1],x[0]))
        (a,s),(b,t)=i,j
        z=sum(r[u]*r[v] for r in rows)
        if i==j:
            diag+=z
            counts['diag']+=1
        elif s<t and (a=='B' or b=='A'):
            counts['orthogonal']+=1
        else:
            cross[a+b,t-s]+=z
            counts['free']+=1
    assert counts==dict(diag=12,orthogonal=60,free=72) and len(cross)==15
    fee=sum(map(abs,cross.values()))
    M=diag+fee+sensor
    return dict(diagonal=c.up(diag),absolute_lags=c.up(fee),clean=c.up(diag+fee),
                sensor=c.up(sensor),M2=c.up(M),relative_to_narrow=c.up(M/F(c.prior['M2'])))

def run():
    x=bound(c.L,c.T+c.D+c.V,c.sensors,c.certificate)
    y=json.loads((c.here/'causal.json').read_bytes())
    assert all(x[k]==y[k] for k in ('clean','sensor','M2','relative_to_narrow'))
    row=json.loads((c.here/'edge.json').read_bytes())
    assert len(row['sensor'])==3
    result=bound(F(row['L']),F(row['R']),sum(map(F,row['sensor'])),vectors)
    assert F(result['M2'])<F(y['M2'])
    return result
if __name__=='__main__':print(json.dumps(run(),indent=1))
