"""Check the displacement inequality by a direct finite decomposition into powers."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import factorial
import json
assert __debug__
here=Path(__file__).resolve().parent
def get(path):return json.loads((here.parent/(path+'.json')).read_bytes())
def decimal(x):
    assert x>0
    a=int(x*10**22)
    return f'{a//10**22}.{a%10**22:022d}'
def ceil_power(x,p):
    # A possible overestimate from floats is checked by exact rational powers.
    q=F(int(float(x)**(1/p)*10**10)+1,10**10)
    while q**p < x:q+=F(1,10**10)
    assert q**p>=x
    return q
def check():
    q=F('2.974')
    m=F('.33624')
    b=F('9.5')
    c=F('.24')
    a=F('.128')
    cp=F('.0015')
    cr=F('.449')
    # Use u=v^15. The t-difference is bounded by evaluating at the right endpoint.
    # After maximizing in P,R the coefficients multiply v^20,v^54,v^30,-v^60.
    # Compare these monomials by scaled AM-GM, only integer powers in verification.
    @cache
    def test(t):
        d=t-a
        f=ceil_power(27*d/(256*cp),3)
        g=ceil_power(3125*d/(46656*cr*q**6),5)
        k=b/q-c
        h=m/q
        # Terms in the excess branch have a common negative derivative at v>=1.14.
        v=F('1.14')
        assert d*v**30 < 19*q
        assert f/3/v**40+F('.9')*g/v**6<h-d/(4*q*q)
        # Find a scale so the negative coefficient absorbs each allocated power.
        w=1.
        for _ in range(110):
            w=((float(f)/3*w**20+.9*float(g)*w**54+.5*float(k)*w**30)/float(h))**(1/60)
        z=F(round(w*1000000),1000000)
        while f/3/z**40+F('.9')*g/z**6+k/2/z**30>h:z+=F(1,1000000)
        return max(d*(2*f*z**20/3+g*z**54/10+k*z**30/2),d*d/(64*cp*c*c))
    # Exact polynomial support at 1-x^11 for each uniform cell.
    N=2048
    margins=[]
    for i in range(N):
        l=a+(1-a)*i/N
        t=l+(1-a)/N
        x=F(round(float(1-l)**(1/11)*10**6),10**6)
        assert 0<=x<=1
        debit=F(1,500) if i==N-1 else 0
        margins.append(359*(F(8,19)*(1-x**19)-(1-l)*(1-x**8))-debit-test(t))
    assert min(margins)>0
    # Bound the same b^2 - 9.5^2 loss by Mills + elementary integration.
    K=45
    # K=45 gives the greatest linear shift. The quadratic coefficient is largest
    # at K=81, use it also for the linear field multiplier, at every K.
    A=[F(),F('.02')*F('2.029')*K+F('.095')*(q+K),F(),F(),F()]
    assert A[1]>F('.02')*F('2.029')*81
    for u,v,w in [(F('.83'),F('.034'),F('.02')*81+F('.81')+F('5.2')/6),
                  (F('.4'),F('.0201'),F('3.9'))]:
        sc=F(1,6) if u>F('.5') else F(3)
        A[1]+=w*u
        A[2]+=w*v+sc*u**2
        A[3]+=2*sc*u*v
        A[4]+=sc*v**2
    d=F('1.6')
    L=[b,A[1]+2*d*A[2]+3*d**2*A[3]+4*d**3*A[4],A[2]+3*d*A[3]+6*d*d*A[4],A[3]+4*d*A[4],A[4]]
    z=F('4.9')
    dens=F('.399')/sum((z*z/2)**j/factorial(j) for j in range(60))
    excess=sum(x*y*factorial(i+j)*dens/z**(i+j+1) for i,x in enumerate(L) for j,y in enumerate(L) if i+j>0)
    assert excess<F('.000037')
    old=get('static_tail/checked')
    stat=F(old['cap_interval'][1])+F('.000001')-F(359*7*11,320000*19)
    assert F(old['cap_interval'][1])**2/(359-F(old['cap_interval'][1]))<F('.000001')
    total=(stat+F('.400854')*cp+F('.000832')*cr+excess)/(1-a)
    K=F('.72')*F('.00165')*(F('.02248327614')-total)
    assert F(old['threshold'])>=F('.02248327614') and F(old['same_statistic_inversion']['p4'])<F('.400854')
    assert F('.00001232')<K<F(get('gram_tail/checked')['K00_lower'])
    return dict(cells=N,margin=decimal(min(margins)),K00_lower=decimal(K))
if __name__=='__main__':print(json.dumps(check(),indent=1))
