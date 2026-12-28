from fractions import Fraction as F
from itertools import product
ps=[p for p in product(range(-3,4),repeat=3) if sum(q*q for q in p)<=9]
P=set(ps); K={p:9*sum(q*q for q in p) for p in ps}; a={p:K[p]+1 for p in ps};N=len(ps);assert N==123
z=sum((F(1,a[p]) for p in ps),F(0));s=z-1
v=F(122)/(82+s/2);delta=5*v/(10+(v+4*s)/2);chi=1/(1+delta);znew=s+chi
cplus=1+z/2;q4=6*(N-sum((F(a[p],1)/(F(K[p])+cplus) for p in ps),F(0)))
assert znew<F('3.868247') and q4<F('40.580443')
assert F('3.186')**2>=q4/4
assert F('54.42')**2>=N+82*z+N*q4/2
assert F('5.23')**4>=6*(N+1)
assert N*znew+82*q4/4+F(5,8)*5*z*q4<43**2
assert 6*(N*F('3.186')**2+43*43)<137**2
h=F(1,250)
EZKmax=sum((F(K[p],a[p]) for p in ps),F(0))
EZKmin=sum((F(K[p],1)/(F(a[p])+znew/2) for p in ps),F(0));chi_low=1/(1+znew/2)
for kind,mult,M,Vnorm,CV,errup,rows in [
    ('J',2,F('51.27'),F(483),F(486),F('76.3'), [('b',(1,1,0),39,'0.07727'),('c',(1,2,0),39,'0.06619')]),
    ('beta',1,F('29.74'),F(155),F(243),F('26.1'), [('b',(1,1,0),15,'0.06792'),('c',(1,2,0),9,'0.06411')])
]:
    S={p:F(0) for p in ps};Vw=F(0);qw=F(0)
    for p in ps:
        for q in ps:
            i=tuple(p[j]+q[j] for j in range(3))
            if i not in P: continue
            c=-(K[p]+K[q]) if kind=='J' else 9*sum(p[j]*q[j] for j in range(3))
            S[i]+=F(4*c*c,a[p]*a[q])
            Wi=2 if i==(0,0,0) else a[i]
            Vw+=F(4*c*c,Wi*a[p]*a[q]);qw+=F(1,Wi*a[p]*a[q])
    assert sum(S.values())+(mult*EZKmax)**2<Vnorm**2
    assert Vw*qw<errup**2 and (mult*EZKmin-errup)*chi_low>M
    for name,i,V_i,marg in rows:
        assert S[i]<V_i**2
        jlo=h-F(a[i])*h*h/2
        rm1=h*h/2*F('3.186')*F('5.23')*Vnorm
        rm2=F('54.42')*(h*h/2*V_i+h**3/6*CV*137)
        result=M*jlo-rm1-rm2
        assert result> 0 and result>F(marg)
        print(kind,name,'strict actual weak mixed lower',float(result))
