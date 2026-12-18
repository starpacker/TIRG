"""Rational inequalities on each action interval plus outward scalar Gaussian bounds."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from mpmath import iv
iv.dps=54
R=iv.mpf
edges=(500,550,600,625,675,725,784,875,961,1120,1296,1450)
plain=(150,300,600,950,1250,1600,2800,3400,6500,4500,13000)
terminal=(200,500,1000,1600,2400,3500,5300,8000,11000,17000,25000)
def guarantee():
    z=R('3.25')
    def phi(t):return iv.exp(-t*t/2)/iv.sqrt(2*iv.pi)
    mark=1-2/iv.pi-2*(4*z+1/z)*phi(z)
    score=mark*(1-2*phi(R(3))/3)
    print('Gaussian retained variance lower',score.a)
    assert score>R('.30')
    assert F('4.5')**2>3**2+F('3.25')**2
    assert F('1.3161')**4>3
a=F('.00035')
b=F('.0018')
beta=F('2.025')
B=F('2e-8')
th=F('.34')
N=10**13
def lower(x):
    t=F(isqrt(x.numerator*N*N//x.denominator),N)
    assert t*t<=x
    return t
def upper(x):
    t=lower(x)+F(1,N)
    assert t*t>x
    return t
def pos(x):return max(F(0),x)
def D(u):return u*u/(1-F('.4')*u*u)
@lru_cache(None)
def factors(T):
    k=upper(2*T)
    delta=F('4.5')*k+2*T
    assert delta<F('.25')
    assert 1+th*F('6.5')*k<F('1.12')
    return k,delta,upper(F('1.55')**2*T*T+beta*B)
M=upper(2*B)
def one(v,w,l,t,g):
    # v<=u<=w, l<=T<=t. Require T>=a for the exact square completion.
    assert 0<=v<w<=1 and a<l<t
    k,delta,q=factors(t)
    z=pos(w*w+w-g)
    hp=max(pos(1-v*v-g),1+w-2*g)
    hm=pos(1-v*v-g)
    dp=8*(2*g-pos(1+w-2*g)/2)
    dm=8*(2*g-pos(1+w-2*v*v-2*g)/2)
    assert dp>0 and dm>0
    c=upper(min(F(16,9)*(1-v*v/3)**3,8*w*w*(1+w*w)+(8+16*w*w/3)*t))
    att=min(1,(1-v*v)**2/(1-8*t))
    core=(c*t+hp*q)**2/dp+(c*t+hm*q)**2/dm
    high=(2*t*z*z+4*z*att*t*t+2*z*hp*k*M)/dp
    y=max(pos(D(v)-(t-a)/(2*b)),(l-a)/(2*b)-D(w))
    slack=b*y*y+l*(D(v)-v*v)+F('.72')*l*l-core-high
    # First moment of the optional trial. For z>0 the omitted high-branch
    # cross term has the favorable sign because E[s*L]=theta*w*P.
    r=(F('1.3161')*k+2*t)**2/2+M+2*(1+w)*(c*t+hp*q)/dp+2*(1-v)*(c*t+hm*q)/dm
    remain=1-F('6.5')*k*th*w/(1-2*delta)
    assert remain>0
    cost=1/(2*(1-delta*delta)*remain)+(1+w)**2/dp+(1-v)**2/dm
    p=v*lower(F('.45')*l)
    gain=th*p*pos(p*(1-th*cost)-r)
    return slack,slack+gain
def prove(i):
    l,r=edges[i:i+2]
    g=F(next(y for x,y in ((625,370),(784,400),(961,450),(1296,500),(1936,550)) if r<=x),1000)
    q0=F(plain[i],10**9)
    q1=F(terminal[i],10**9)
    todo=[(F(0),F(1),F(l,10**6),F(r,10**6),0,0)]
    area=F(0);n=0
    while todo:
        v,w,L,T,k,j=todo.pop()
        p,q=one(v,w,L,T,g)
        if p>=q0 and q>=q1:
            area+=(w-v)*(T-L);n+=1
            continue
        assert k+j<34,(i,float(v),float(L),float(p),float(q))
        if k<=j+4:
            x=(v+w)/2
            todo.extend([(v,x,L,T,k+1,j),(x,w,L,T,k+1,j)])
        else:
            x=(L+T)/2
            todo.extend([(v,w,L,x,k,j+1),(v,w,x,T,k,j+1)])
    assert area==F(r-l,10**6)
    print(l,r,'gamma',g,'rebates 1e-9',plain[i],terminal[i],'cells',n,flush=True)
if __name__=='__main__':
    assert __debug__
    guarantee()
    for i in range(len(plain)):prove(i)
