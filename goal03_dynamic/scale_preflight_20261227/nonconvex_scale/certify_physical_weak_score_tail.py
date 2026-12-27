"""Rigorous high-energy tail of the actual passive projected weak score.
No claim for the center contribution or finite g. All arithmetic outward rational.
"""
from certify_passive_camera_energy import F,keys,ks,plus,minus,ex,sqrtup
from collections import defaultdict
from math import factorial,isqrt
from pathlib import Path
import json
T=F(2,125);S=set(keys);m=F(7,4);q={k:m+ks[k]for k in keys};v={k:1/q[k]for k in keys};V=sum(v.values())
# Exact Gaussian comparison mu/gamma <= 4 (previous exact tangent certificate).
# Exact Wick vector norm for b=Pi|grad X|² and B0=-(1+K)X-Pi X³/6.
pair=defaultdict(F);b0=sum(ks[k]*v[k]for k in keys)
b2=b0*b0
for i in keys:
    for j in keys:
        k=plus(i,j)
        if k in S:b2+=2*((ks[i]+ks[j]-ks[k])*F(1,2))**2*v[i]*v[j]
        pair[k]+=v[i]*v[j]
B2=sum((1+ks[k]+V/2)**2*v[k]for k in keys)
B2+=sum(v[i]*pair.get(minus(k,i),F())for k in keys for i in keys)/6
# Exact rational root at scale 10^100. Use successive sqrt for powers of two.
def root(x,p):
    assert p>0 and (p&(p-1))==0
    while p>1:x=sqrtup(x,10**100);p//=2
    return x
def lp(p,degree,norm2):
    # Gaussian vector polynomial hypercontractivity + density sup.
    assert p>=2
    return root(F(4),p)*root(F(p-1),2)**degree*root(norm2,2)
def score(p):
    # reverse Poincare gradient resolvent integral pi/2 < 11/7
    b=lambda r:lp(r,2,b2);B=lambda r:lp(r,3,B2)
    G=lambda r:F(11,7)*b(2*r)*B(2*r) # ||grad h||_r
    h=p*G(2*p) # h odd, Poincare on sign(h)|h|^p.
    U=h+root((2*p-1)*T/2,2)*b(2*p)
    source=(b(2*p)+G(2*p))*G(2*p)
    ell_change=(T+root(2*(p-1)*T,2)*F(11,7))*source
    return U*U+ell_change
def gamma_tail(E):
    # shape 15, split argument to ensure Taylor ratio <1.
    n=(E+49)//50
    a,b=ex(F(-E,n));return b**n*sum(F(E**j,factorial(j))for j in range(15))
def fee(p,E,s):
    # P_mu(C tail) <= ||R||_2 sqrt(P_gamma tail), ||R||_2<=98.
    prob=min(F(1),98*root(gamma_tail(E),2))
    # exponent 1-2/p; root using power of two, repeated truncation outward.
    return s*s*root(prob,p)**(p-2)
def run():
    pset=[4,8,16,32,64]
    sc={p:score(p)for p in pset};rows=[]
    for E in [60,80,100,120,140,160,180,200,220,240,260,280,300,350,400]:
        f={p:fee(p,E,s)for p,s in sc.items()};p=min(f,key=f.get)
        rows.append(dict(energy=E,reference_tail_upper=float(gamma_tail(E)),best_p=p,tail_norm2_upper=float(f[p]),tail_norm2_upper_decimal_grid=str(F(-(-f[p].numerator*10**60//f[p].denominator),10**60))))
    print('exact Gaussian norms',float(b2),float(B2));print('score Lp', {p:float(x)for p,x in sc.items()});print(rows)
    out=dict(scope='actual passive model weak A score tail in physical camera energy, all numerical bounds outward rational; intentionally coarse; finite g not covered',gaussian_b_norm2=float(b2),gaussian_B0_norm2=float(B2),score_lp_upper={p:float(x)for p,x in sc.items()},rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
