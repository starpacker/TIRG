from itertools import product
from fractions import Fraction as F
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9]
P=set(ps);K={p:9*sum(q*q for q in p) for p in ps};a={p:K[p]+1 for p in ps}
z=sum((F(1,a[p]) for p in ps),F(0));s=z-1
v=F(122)/(82+s/2);delta=5*v/(10+(v+4*s)/2);chi=1/(1+delta);znew=s+chi
for name,i,bound_E,ej,eb in [
    ('b',(1,1,0),F('.698577'),F('31.16'),F('10.65')),
    ('c',(1,2,0),F('2.296515'),F('56.49'),F('19.31'))
]:
    B={p for p in ps if tuple(p[j]+i[j] for j in range(3)) not in P}
    eq=F(0)
    for q in ps:
        for p in ps:
            k=tuple(-q[j]-p[j] for j in range(3))
            if k not in P:continue
            d=int(q in B)+int(p in B)+int(k in B)
            eq+=F(4*d*d,a[q]*a[p]*a[k])
    assert eq<bound_E
    for kind,Vw,err,edge in [('J',5557,F('76.3'),ej),('beta',649,F('26.1'),eb)]:
        assert 4*edge*edge>=eq*Vw
        coeff={}
        for p in ps:
            kpplus=9*sum((p[j]+i[j])**2 for j in range(3))
            coeff[p]=(4*K[p]+2*K[i]-2*int(p in B)*(K[p]+kpplus)) if kind=='J' else (2*K[p]-int(p in B)*(K[p]+kpplus-K[i]))
        coeff={p:F(coeff[p]+coeff[tuple(-x for x in p)],2) for p in ps}
        bulk=sum((c/(a[p]+znew/2) if c>=0 else c/a[p] for p,c in coeff.items()),F(0))
        low=bulk-3*err-edge
        if kind=='J': assert low>F('77.96' if name=='b' else '8.60')
        if kind=='beta' and name=='b': assert low>F('32.94')
        print(name,kind,'edge variance upper',float(eq),'bulk lower',float(bulk),'curvature lower',float(low))
