from itertools import product
from fractions import Fraction as F
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9]
P=set(ps);K={p:9*sum(q*q for q in p) for p in ps};a={p:K[p]+1 for p in ps}
z=sum((F(1,a[p]) for p in ps),F(0));s=z-1
v=F(122)/(82+s/2);delta=5*v/(10+(v+4*s)/2);chi=1/(1+delta);znew=s+chi
chi_low=1/(1+znew/2);EZKmin=sum((F(K[p],1)/(F(a[p])+znew/2) for p in ps),F(0))
S_V_up={'J':F(5557)/2,'beta':F(649)/2}
err={'J':F('38.15'),'beta':F('13.05')}
for kind,gmult,Hlo,Mlo,curvlo in [('J',2,'188.6140','64.28','339.0'),('beta',1,'100.3320','34.19','187.6')]:
    assert err[kind]**2>=S_V_up[kind]*F('1.047')/2
    gamma=gmult*EZKmin
    assert gamma-err[kind]>F(Hlo)
    assert (gamma-err[kind])*chi_low>F(Mlo)
    assert 2*gamma-3*err[kind]>F(curvlo)
    print(kind,'Hprime lower',float(gamma-err[kind]),'M upper',float(-(gamma-err[kind])*chi_low),'zero curvature lower',float(2*gamma-3*err[kind]))
for name,i,ej,eb in [('b',(1,1,0),F('15.58'),F('5.325')),('c',(1,2,0),F('28.245'),F('9.655'))]:
    B={p for p in ps if tuple(p[j]+i[j] for j in range(3)) not in P}
    eq=F(0)
    for q in ps:
        for p in ps:
            k=tuple(-q[j]-p[j] for j in range(3))
            if k not in P:continue
            d=int(q in B)+int(p in B)+int(k in B)
            eq+=F(2*d*d,a[q]*a[p]*a[k]) # inner even BL half
    for kind,edge,marg in [('J',ej,'207.99' if name=='b' else '151.29'),('beta',eb,'77.41' if name=='b' else '6.44')]:
        assert 4*edge*edge>=eq*S_V_up[kind]
        coeff={}
        for p in ps:
            kpplus=9*sum((p[j]+i[j])**2 for j in range(3))
            coeff[p]=(4*K[p]+2*K[i]-2*int(p in B)*(K[p]+kpplus)) if kind=='J' else (2*K[p]-int(p in B)*(K[p]+kpplus-K[i]))
        coeff={p:F(coeff[p]+coeff[tuple(-x for x in p)],2) for p in ps}
        bulk=sum((c/(a[p]+znew/2) if c>=0 else c/a[p] for p,c in coeff.items()),F(0))
        low=bulk-3*err[kind]-edge
        assert low>F(marg)
        print(kind,name,'strict compensated curvature lower',float(low))
