"""Uniform spectral check via a fixed-point upward grid. All recurrences use integers."""
from fractions import Fraction as F
from pathlib import Path
from mpmath import iv
iv.dps=57
R=iv.mpf
S=10**15
N=8192
def ceildiv(a,b):
    assert a>=0 and b>0
    return (a+b-1)//b
def up(v):
    k=int(float(v.b)*S)+2
    while R(k)/S<=v:k+=1
    assert R(k)/S>v
    return k
def cosh(x):return (iv.exp(x)+iv.exp(-x))/2
def sinh(x):return (iv.exp(x)-iv.exp(-x))/2
D=R('.55')
A=up(cosh(D/32)-1);B=up(sinh(D/32))
a=up(cosh(D/2)-1);b=up(sinh(D/2))
C=up((1+cosh(R('.30')))*iv.exp(D)/4)
E,Fo=R('6.97628544e-7'),R('3.141107333e-6')
def make(data):
    v,e,l,*prices=data
    lam=l*(S//10**6)
    init=(ceildiv(S*10**6,v),ceildiv(S*10**6,e))
    stages=[]
    # w first multiplies the innovation by 1/w. N^T(1/w) appears in the denominator.
    for i in range(47):
        f,g=prices[2*i:2*i+2]
        def coef(x,y):return ceildiv(10**5*(A*y+B*x),x*y)
        stages.append((f*(S//10**5),g*(S//10**5),coef(f,g),coef(g,f)))
    return lam,init,stages,(v*E+e*Fo)/10**6
def step(u,z,w,c,L):
    # For t=z/N..(z+1)/N, replace p by its upper bound, then maximize the affine RHS.
    r=S*S-u*c
    assert r>0
    v=ceildiv(S*S*u,r)
    t=z+int(v>w)
    return L+ceildiv(v*t+w*(N-t),N)
def envelope(left,right,lam,k):
    # T=.5*(1-t^8), with T decreasing. right>=left.
    assert left<=right and lam*right<S*S
    d=ceildiv(S*(N**8-k**8),2*N**8)
    y=S*S-lam*left
    z=S*S-lam*right
    num=left*(S-d)*z+right*d*y
    den=y*z
    return ceildiv(S*S*num,S*den+lam*num)
def price(kind,table):
    lam,L,stages,charge=make(table)
    if kind in ('passive','odd'):left,right=0,S
    if kind=='mixed':left,right=S,S
    if kind=='joint':left,right=S//2,C
    extra=(0,0) if kind=='passive' else (ceildiv(a*S,lam),ceildiv(b*S,lam))
    vmax=0
    for k in range(N):
        p,q=L
        for x,y,c,d in stages:
            p=step(p,k,x,c,L[0]);q=step(q,k,y,d,L[1])
        v=envelope(left,right,lam,k)
        vmax=max(vmax,(v+extra[0])*p,extra[1]*q)
    gross=iv.sqrt(charge*vmax/(S*S))
    print(kind,'grid',N,'upper',gross.b,flush=True)
    return gross.b
def run():
    data=Path(__file__).with_name('prices.tsv').read_text().splitlines()
    assert len(data)==97
    prices=list(zip(*[[int(k) for k in r.split()] for r in data]))
    P,Q,M,J=[price(kind,row) for kind,row in zip(('passive','odd','mixed','joint'),prices)]
    assert P<R('.005255535') and Q<R('.011101806') and M<R('.012635729') and J<R('.011149356')
    alpha=1/(1-iv.exp(-R('1.37')))
    tv=R('6.421563e-9')*(iv.exp(R('.30'))-iv.exp(-R('1.37')))
    test=R('.00075324060471612')
    budget=iv.sqrt(test/alpha-tv)-J
    print('allowed norm of projected T4 trial to improve',budget.a)
    print('at trial norm .0124, upper',(alpha*((J+R('.0124'))**2+tv)).b)
    print('naive H residual bound',(iv.sqrt((E+Fo)*(iv.exp(48*D/32)-1)/(iv.exp(D/32)-1))*iv.exp(D/4)).b)
    assert budget>R('.0124')
if __name__=='__main__':
    assert __debug__
    run()
