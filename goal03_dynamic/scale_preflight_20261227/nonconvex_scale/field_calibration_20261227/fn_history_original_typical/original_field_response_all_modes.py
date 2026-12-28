"""Original R3 exact lower bound of ordinary same-mode conjugate-field susceptibility.
Synchronous coupling theorem, original density moment protection. No new trajectories.
"""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib,sys
sys.set_int_max_str_digits(0)
from math import isqrt,prod,factorial
from collections import Counter,defaultdict
from decimal import Decimal
# Reuse exact original 123-mode algebra, not physical integrator.
P=Path(__file__).resolve().parent
src=(P/'pentad_controls12.py').read_text()
exec(src[:src.index('# W_A* Q')]+src[src.index('def proj(P):'):src.index('Zo=proj(Z)')])
G4={}
for hx,gn,gv in json.load(open(P/'TIRG_Phase03_typical/upper/raw/g.json'),parse_float=Decimal):
    w=word(tuple(modes[i]for i in bytes.fromhex(hx)));G4[orbitkey(w)]=F(round(F(gv)*10**12),10**12)if hx else F(1)
assert len(G4)==848
eps=F('.345526233362120686')
def up(v):
    D=10**60; n=isqrt(v.numerator*D*D//v.denominator); return F(n+(n*n*v.denominator<v.numerator*D*D),D)
def moment(kind):
    raw=defaultdict(F)
    for k in modes:
        weight=F(1) if kind=='Z' else K(k)
        if not weight:continue
        raw[()]+=weight*s[k]
        raw[word((k,neg(k)))]+=weight
        if k==zero:raw[()]+=weight*m*m;raw[(zero,)]+=2*weight*m
    O=proj(raw)
    center=sum(v*G4.get(w,F())*prod(s[k]for k in w)for w,v in O.items())
    variance=sum(v*v*wgt(w)for w,v in O.items()if w)
    # independent Gaussian moment variance exact
    check=2*sum((F(1) if kind=='Z' else K(k))**2*s[k]**2 for k in modes)
    if kind=='Z':check+=4*m*m*s[zero]
    assert variance==check
    return center,variance,center+eps*up(variance)
Zc,Zv,ZU=moment('Z');Gc,Gv,GU=moment('G')
theta=F('.8208');u=F(1);g=F('.02');r0=F(1)
# All witnesses valid at every ε in (.8208,1); variance-only exact minimization over chosen rational grid.
rows=[]
for K0 in sorted(set(K(k)for k in modes)):
    cand=[]
    for i in range(821,1000):
        e=F(i,1000);kap=1-theta/e;gam=(1-e)/2
        den=r0+(K0+4*g*g*GU)/kap+u*ZU/(4*gam)
        cand.append((den,e,kap,gam))
    den,e,kap,gam=min(cand)
    rows.append(dict(K=str(K0),epsilon=str(e),kappa=str(kap),gamma=str(gam),susceptibility_lower=str(1/den),
      susceptibility_lower_display=float(1/den),upper_display=1.0))
out=dict(scope='original continuous H=0 R3 ordinary same-mode physical field susceptibility under inherited exact density and R3 SOS; no mass cross or RG claim',Z_center=str(Zc),Z_variance=str(Zv),Z_upper=str(ZU),Z_upper_display=float(ZU),gradient_center=str(Gc),gradient_variance=str(Gv),gradient_upper=str(GU),gradient_upper_display=float(GU),rows=rows)
(P/'ORIGINAL_FIELD_RESPONSE_ALL_MODES.json').write_text(json.dumps(out,indent=2)+'\n')
print('Z upper',float(ZU),'gradient upper',float(GU))
for r in rows:print(r['K'],r['susceptibility_lower_display'],r['epsilon'])
