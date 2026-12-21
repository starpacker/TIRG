"""Full path posterior, with the true Hodge defect separated before taking high moments."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,ceil,isqrt
from itertools import combinations
import json
here=Path(__file__).resolve().parent
assert __debug__
def read(x):return json.loads((here.parent/(x+'.json')).read_bytes())
def up(x,n=20):
    y=ceil(x*10**n)
    return f'{y//10**n}.{y%10**n:0{n}d}'
def rt(x):
    n=isqrt(ceil(x)-1)+1
    assert n*n>=x
    return n
def eighth(x,S=10**18):
    if not x:return F()
    n=rt(rt(rt(x*S**8)))
    return F(n,S)
def barrier(k,N=10000):
    # Scaled by 2 N^2 S, N S and S for the function, slope and curvature respectively.
    S=9*10**28
    p,q=k.numerator,k.denominator
    a=F(19,20)*k/3
    h=F(1,20)
    assert 3*a*(1+k*a*h*h)<=k and N%100==0
    M=2*N*N*S
    f=M*a*a*h**4
    d=N*S*4*a*a*h**3
    f,d=floor_exact(f),floor_exact(d)
    rho=ceil(S*h**4/(a*a))
    for i in range(N//20,N):
        # r/S <= sqrt(f / M). w/(1-w) <= k r/S.
        r=isqrt(f*S*S//M)
        c=(4*S*p*r*N**4)//((S*q+p*r)*(N**2-i**2)**2) if i<99*N//100 else 0
        assert c>=0
        R=S*M*(i+1)**8
        D=N**8*f
        rho=max(rho,(R+D-1)//D)
        f+=2*d+c
        d+=c
    return F(rho,S)
def floor_exact(x):
    assert x.denominator==1
    return x.numerator
def uniform(a,b,h,M):
    # x_i/S bounds sqrt(E f). Monotonicity bounds an entire time cell by its right endpoint.
    S=10**23
    v=ceil(a*h*S*S/M)
    w=ceil(b*h*S/M)
    x=0
    yield F()
    for _ in range(M):
        x=(w+rt(w*w+4*(v+x*x))+1)//2
        yield F(x*x,S*S)
def envelope(h=F(1,250),M=8192):
    t=F(read('local_residual/paired')['squared_upper'])
    u=F(read('controlled_tilt/basis')['A']['full']['U4'])
    assert t<F('.018757') and u<F('1.88424')
    vals=[F(1)]*(M+1)
    norms={}
    for k in map(F,('1.75','2','2.25','2.5','3','4')):
        r=barrier(k)
        norms[str(k)]=up(r)
        for i,w in enumerate(uniform(t,k*u*u,h,M)):
            vals[i]=min(vals[i],r*w)
    assert vals[0]==0 and all(b>=a for a,b in zip(vals,vals[1:]))
    return vals,norms
def run(M=8192):
    h=F(1,250)
    vals,norms=envelope(h,M)
    assert M%256==0
    n=[eighth(x) for x in vals]
    area=F()
    simple=F()
    z=h*81/2
    # Uniform Taylor-Bernstein upper for exp(z*s) on s in [0,1].
    ts=[F(z**i,factorial(i)) for i in range(11)]+[2*z**11/factorial(11)]
    for i in range(1,M+1):
        y=F(i,M)
        x=n[i]*F(2*M-2*i+1,2*M*M)
        simple+=x
        area+=x*sum(u*y**j for j,u in enumerate(ts))
    eps=[]
    w=list(map(F,('.115','.195','.92')))
    for K in (9,18,45):
        r=h*abs(81-2*(K+3))/2
        v=sum(r**(2*j)/factorial(2*j+1) for j in range(7))+2*r**14/factorial(15)
        eps.append(1-1/v)
    DD={str(i)+str(j):up((w[j]-w[i]+w[i]*eps[i])*area) for i,j in combinations(range(3),2)}
    return dict(duration=str(h),time_cells=M,barrier_rho=norms,DD=DD,
                eta8_moment_upper=up(vals[-1]),eta8_norm_upper=up(n[-1]),
                plain_area=up(simple),exp_area=up(area),
                norm_grid=[up(x) for x in n[::M//256]])
if __name__=='__main__':print(json.dumps(run(),indent=1))
