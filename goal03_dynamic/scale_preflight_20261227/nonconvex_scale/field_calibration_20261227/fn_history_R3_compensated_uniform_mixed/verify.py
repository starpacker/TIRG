from fractions import Fraction as F
from itertools import product
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9]
P=set(ps); K={p:9*sum(q*q for q in p) for p in ps}; a={p:K[p]+1 for p in ps}; N=len(ps); assert N==123
z=sum(F(1,a[p]) for p in ps); s=z-1
v=F(122)/(82+s/2); delta=5*v/(10+(v+4*s)/2); chi=1/(1+delta); zn=s+chi
q4=6*(N-sum(F(a[p],1)/(K[p]+1+z/2) for p in ps))
glo=sum(F(K[p],1)/(a[p]+zn/2) for p in ps); ghi=sum(F(K[p],a[p]) for p in ps)
eq8=35*z*z*q4
assert z<F('4.167796') and zn<F('3.868247') and glo>F('113.3820')
assert eq8<F('157.1')**2 and F('4.79')**4>=(q4*q4+40*z*q4)/16
assert F('1.83')**8>N and F('3.34')**4>N
assert F('16.4')**2>N+ghi+zn+q4/2
S={}; W={}; qW=F(0)
for typ in ['J','beta','b']:
    d={p:F(0) for p in ps}
    for p,q in product(ps,repeat=2):
        i=tuple(p[j]+q[j] for j in range(3))
        if i not in P:continue
        c=-(K[p]+K[q]) if typ=='J' else 9*sum(p[j]*q[j] for j in range(3)) if typ=='beta' else F(1,2)
        d[i]+=2*c*c/(a[p]*a[q]) # improved actual even Poincare
    S[typ]=d; W[typ]=sum(d[i]/(2 if i==(0,0,0) else a[i]) for i in ps)
assert sum(S['J'].values())<F(297)**2 and 4*sum(S['b'].values())<F('5.27')**2
assert sum(a[p]**2*S['b'][p] for p in ps)+(zn/2)**2<F(120)**2
assert q4/4<F('3.186')**2
assert W['J']*W['b']<F('38.15')**2 and W['beta']*W['b']<F('13.05')**2
pairs=[(i,p,tuple(i[j]+p[j] for j in range(3))) for i,p in product(ps,repeat=2) if tuple(i[j]+p[j] for j in range(3)) in P]
assert len(pairs)+sum(F(a[q],a[p]) for i,p,q in pairs)+F(N,2)*q4<F('160.7')**2
assert 1+F('3.186')+F('160.7')+120+F('3.34')*F('157.1')/4<F('416.1')
assert F('416.1')<417
# LV0 Bochner: 4 Tr K² +4 E (KX)^T Hess U KX <=8 Σ K² +2 sqrt(q4*3*(ΣK²/a)²)
sk2=sum(k*k for k in K.values()); sk2a=sum(F(K[p]**2,a[p]) for p in ps)
boundSq=1818**2-8*sk2
assert boundSq>0 and boundSq**2>4*q4*3*sk2a**2
assert F('1.881')**2>F('1.733')+F('1.803') and F('1.733')**2>3 and F('1.803')**2>F(13,4)
h=F(1,250)
for typ,mult,err,Sbound,V2,V4,V0,sX,Lv in [
    ('beta',1,F('13.05'),F('324.5'),72,199,22,97,1818),
    ('J',2,F('38.15'),F('2778.5'),300,828,49,293,3636)]:
    d=S[typ]; S0=2*sum(d.values()) # gradient squared reference sum
    assert W[typ]<Sbound
    assert sum(d.values())+err*err<V2**2 and d[(0,0,0)]+err*err<V0**2
    assert (V4-err)**2>F('1.881')**2*S0
    assert sX**4>6*Sbound*(N*Sbound+V2**2)
    c2=2*mult*F('113.3820')-3*err
    fee=sX*417+F('16.4')*(V0+Lv+F('4.79')*V4)
    lower=h*h*c2/2-h**3*fee/6
    print(typ, 'p2 low',float(c2),'third error constant',float(fee),'finite h lower',float(lower),'exact',str(lower))
    if typ=='beta': assert lower>F('0.00047')
    if typ=='J': assert lower>F(0)
