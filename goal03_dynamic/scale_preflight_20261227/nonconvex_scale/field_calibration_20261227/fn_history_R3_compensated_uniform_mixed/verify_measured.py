from fractions import Fraction as F
from itertools import product
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9];P=set(ps);K={p:9*sum(q*q for q in p) for p in ps};a={p:k+1 for p,k in K.items()}
z=F('3.868247');q4=F('40.580443');sq5=F('14.245')
assert sq5**2>5*q4
for i,AB,LVJ,LVb,cJ,cb in [((1,1,0),394,2623,1079,F('207.99'),F('77.41')),((1,2,0),405,2473,687,F('151.29'),F('6.44'))]:
    rows=[(p,q,tuple(p[j]+q[j]-i[j] for j in range(3))) for p,q in product(ps,repeat=2) if tuple(p[j]+q[j]-i[j] for j in range(3)) in P]
    Lb=F('144.43') if i==(1,1,0) else F('131.57')
    ab=F('118.07') if i==(1,1,0) else F('141.43')
    assert Lb**2>len(rows)+sum(F(a[r],a[p]) for p,q,r in rows)+F(len(ps),2)*q4
    assert ab**2>sum(F(a[r]**2,2*a[p]*a[q]) for p,q,r in rows)+(a[i]*z/2)**2
    assert Lb+ab+F('3.34')*F('157.1')/4<AB
    mask=[(p,tuple(p[j]+i[j] for j in range(3))) for p in ps if tuple(p[j]+i[j] for j in range(3)) in P]
    assert len(mask)+sum(F(a[q],a[p]) for p,q in mask)+sq5/2*sum(F(1,a[p]) for p,q in mask)<15**2
    ls=[(p,tuple(i[j]-p[j] for j in range(3))) for p in ps if tuple(i[j]-p[j] for j in range(3)) in P]
    for typ,lvc,curv,sx,V4 in [('J',LVJ,cJ,293,828),('beta',LVb,cb,97,199)]:
        cs=[-(K[p]+K[q]) if typ=='J' else 9*sum(p[j]*q[j] for j in range(3)) for p,q in ls]
        assert 4*sum(c*c for c in cs)+sum(F(4*c*c*a[p],a[q]) for (p,q),c in zip(ls,cs))+sq5/2*sum(F(4*c*c,a[q]) for (p,q),c in zip(ls,cs))<lvc**2
        fee=sx*AB+15*(lvc+V4*F('4.79')); ceiling=750*curv
        assert fee>ceiling
        print(i,typ,'fee',float(fee),'ceiling',float(ceiling))
