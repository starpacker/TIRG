"""Independent interval check of the two debit reductions in the real gate comparison."""
from fractions import Fraction as F
from pathlib import Path
from math import comb
from mpmath import iv
iv.dps=33
R=iv.mpf
root=Path(__file__).resolve().parents[2]
src=root/'goal03r4_next/a_dynamic'
def minimum(*xs):
    return R([min(z.a for z in xs),min(z.b for z in xs)])
def maximum(*xs):return -minimum(*(-x for x in xs))
def pos(x):return maximum(x,R(0))
def D(x):return x/(1-R('.4')*x)
def hcost(x,t,g):
    # x=u^2, z=sqrt(2T), c for the mixed Ito remainder.
    u=iv.sqrt(x)
    z=iv.sqrt(2*t)
    c=iv.sqrt(minimum(16*(1-x/3)**3/9,8*x*(1+x)+(8+16*x/3)*t))
    m=minimum(R(1),(1-x)**2/(1-8*t))
    M=R('.0002');Q=iv.sqrt((R('1.55')*t)**2+R('2.025')*R('2e-8'))
    # The 2 here is outside the sign average. These are interval extensions.
    V=R(0);G=R(0);C=R(0)
    for high in (True,False):
        sign=1 if high else -1
        rho=1+sign*u
        if high:
            shift=pos(x+u-g)
            h=maximum(pos(1-x-g),1+u-2*g)
            denom=16*g-4*pos(1+u-2*g)
        else:
            shift=R(0)
            h=pos(1-x-g)
            denom=16*g-4*pos(1+u-2*x-2*g)
        assert denom>0
        V+=((c*t+h*Q)**2+2*t*shift**2+4*m*t*t*shift+2*h*shift*z*M)/denom
        G+=2*rho*(c*t+h*Q)/denom
        C+=rho**2/denom
    # J - T u^2 + .72 T^2 - V, the square completed, D-u^2 as a ratio.
    a,b=R('.00035'),R('.0018')
    gap=b*(D(x)-(t-a)/(2*b))**2+t*R('.4')*x*D(x)+R('.72')*t*t-V
    theta=R('.34')
    delta=R('4.5')*z+2*t
    # For verification use the stated 1/(1-2*delta) and 1/(1-delta^2).
    remain=1-R('6.5')*theta*u*z/(1-2*delta)
    assert delta<R('.25') and remain>0
    C+=1/(2*(1-delta**2)*remain)
    G+=(R('1.3161')*z+2*t)**2/2+M
    p=iv.sqrt(R('.45')*t*x)
    extra=theta*p*pos(p*(1-theta*C)-G)
    return gap,gap+extra
def interval(a,b):
    return R([(R(a.numerator)/a.denominator).a,(R(b.numerator)/b.denominator).b])
def confirm(k):
    low,high,ordinary,terminal=k
    g=R(next(y for x,y in ((25,370),(28,400),(31,450),(36,500),(44,550)) if high<=x*x))/1000
    # Independently use the square of the posterior mean as the splitting variable.
    stack=[(F(0),F(1),F(low,10**6),F(high,10**6),0)]
    leaves=F(0);count=0
    while stack:
        a,b,c,d,n=stack.pop()
        x,t=interval(a,b),interval(c,d)
        v,w=hcost(x,t,g)
        if v*10**9>ordinary and w*10**9>terminal:
            leaves+=(b-a)*(d-c);count+=1
        else:
            assert n<46
            if (b-a)>1000*(d-c):
                m=(a+b)/2
                stack.extend([(a,m,c,d,n+1),(m,b,c,d,n+1)])
            else:
                m=(c+d)/2
                stack.extend([(a,b,c,m,n+1),(a,b,m,d,n+1)])
    assert leaves==F(high-low,10**6)
    return low,high,ordinary,terminal,count
def data():
    lines=(src/'cells.txt').read_text(encoding='utf-8').splitlines()[1:]
    vals=[tuple(map(int,(v[0],v[1],v[6],v[7]))) for row in lines for v in [row.split()]]
    assert len(vals)==11 and all(l[1]==r[0] for l,r in zip(vals,vals[1:]))
    assert vals[0][0]==500 and vals[-1][1]==1450
    return vals
def constants():
    z=R('3.25')
    def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
    v=(1-2/iv.pi-(8*z+2/z)*phi(z))*(1-2*phi(R(3))/3)
    assert v>R('.30846')
    assert R('1.3161')**4>3
    for j in range(27,43):
        d=R('2.28')*(1-R('.99732')**j)/R('2.68')
        assert R('1.48')<25*d<R('2.28') and d<R('.092')
    assert R('6.5')*R('.34')*iv.sqrt(2*R('.00145'))<R('.12')
    assert R('3.25')**2+9<R('4.5')**2
    print('Gaussian retained variance',v.a)
if __name__=='__main__':
    assert __debug__
    from concurrent.futures import ProcessPoolExecutor
    constants()
    with ProcessPoolExecutor(4) as pool:
        for row in pool.map(confirm,data()):print('joint interval, rebates, verified cells',*row,flush=True)
