"""Conditional OU continuation of the original four consecutive B edges."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from functools import cache
from itertools import permutations,product
from math import prod,factorial as fac,ceil,isqrt
import json,sys
here=Path(__file__).resolve().parent
def load(name):return json.loads((here.parent/(name+'.json')).read_bytes())
sigma=F(load('density_mark_center/mass_checked')['sigma'])
h=F(1,250)
u=(12,21,48)
q=[F(j)-F('.026')for j in u]
w0=list(map(F,['-.115','-.195','-.92']))
axes=[(1,0,0),(1,1,0),(-2,-1,0)]
legs=range(3)
def rnd(x,b=10**23):return F(ceil(x*b),b)
def out(x,b=10**21):
    z=ceil(x*b);return ('-'if z<0 else '')+str(abs(z)//b)+'.'+str(abs(z)%b).zfill(21)
def root(x,n=2):
    assert x>=0
    if not x:return F()
    D=10**23
    m=int(x*D**n)
    k=m
    for _ in range(n.bit_length()-1):k=isqrt(k)
    assert n in (2,4,8)
    return F(k+int(k**n<x*D**n),D)
def exp(x):
    # Lower and upper bracket to a common grid.
    assert 0<=x<1
    p=F(1);t=p
    for j in range(1,20):
        t*=(-x)/j;p+=t
    return -rnd(-p),rnd(p-t*x/20)
def evaluate_weights():
    weights=[]
    for a,w in zip(u,w0):
        b=81-a
        l=min(a,b);r=max(a,b)
        I0=(exp(l*h)[0]-exp(r*h)[1])/(r-l)
        I1=(exp(l*h)[1]-exp(r*h)[0])/(r-l)
        assert I1>=I0>0
        W=F(round(10**17*h*w/I0),10**17)
        assert max(abs(W-h*w/I)for I in (I0,I1))<F('1e-17')
        weights.append(W)
    return weights
W=evaluate_weights()
rho=[exp(v*h)[1]for v in q]
Q=sum(q)
tau=exp(Q*h)[1]
def previous(e):
    b=sum(W[i]*(rho[i]-prod(rho[j]for j in legs if j!=i))for i in legs)
    return b*sum(tau**j for j in range(4-e))
def angular():
    tab=Counter()
    for p,s in product(permutations(legs),product([-1,1],repeat=3)):
        def apply(x):return tuple(x[i]*z for i,z in zip(p,s))
        tab[tuple(apply(x)in (x,tuple(-j for j in x))for x in axes)]+=1
    assert sum(tab.values())==48
    return tab
pattern=angular()
@cache
def mean(H):
    return prod(fac(t)/m**t for t,m in zip(H,q))
@cache
def cov(H,J):
    return mean(H)*mean(J)*(sum(p*prod(fac(i+j)//(fac(i)*fac(j))if c else 1 for i,j,c in zip(H,J,s))for s,p in pattern.items())/F(48)-1)
def upper(poly):
    m=sum(v*mean(H)for H,v in poly.items())
    var=sum(v*w*cov(H,J)for H,v in poly.items()for J,w in poly.items())
    return rnd(m+sigma*root(var))
@cache
def basis():
    raw=load('density_tri_variance/extended')
    ix=list(map(tuple,raw['powers']))
    return ({i:rnd(F(x))for i,x in zip(ix,raw['means'],strict=True)},
         {(i,j):rnd(F(v))for i,line in zip(ix,raw['gram'],strict=True)for j,v in zip(ix,line,strict=True)})
def supported(poly):
    a,z=basis()
    assert all(x>=0 for x in poly.values())
    m=poly.get((0,0,0),F())+sum(a[k]*v for k,v in poly.items()if any(k))
    sq=sum(x*y*z[i,j]for i,x in poly.items()if any(i)for j,y in poly.items()if any(j))
    return rnd(m+sigma*root(sq))
def field(i,p):
    return root(upper({tuple(p//2*int(t==i)for t in legs):F(1)}),p)
def inputs():
    tab=load('density_history_filter/moments')['1']
    d=load('density_force_p/creator')
    pad=F(load('density_round_three/spectra')['multiplier'])
    force4=[root(F(tab[a]['norm4_squared']))for a in 'adc']
    force8=[]
    for a in 'adc':
        x,y=(F(d[a]['higher'][str(j)])*pad for j in [8,16])
        force8.append(root(x**8+sigma*y**8,8))
    joint4=root(F(load('density_history_filter/joint')['B']['norm4sq'][0])/2)
    return force4,force8,joint4
D4,D8,DU=inputs()
fieldL={p:[field(i,p)for i in legs]for p in (4,8)}
def fixed(e):
    b=previous(e+1)
    A=[]
    for i in legs:
        j,k=(i+1)%3,(i+2)%3
        V={():W[i]-W[j]*rho[k]-W[k]*rho[j]+b*rho[j]*rho[k],
           (k,):-W[j]+b*rho[j],(j,):-W[k]+b*rho[k],tuple(sorted((j,k))):b}
        A.append({s:rnd(abs(v)+F('1e-14'))for s,v in V.items()})
    return A
def polys(H,nu):
    second=Counter();fourth=Counter()
    for i,Li in enumerate(H):
        for S,x in Li.items():
            key=tuple(int(j!=i and j not in S)for j in legs)
            second[key]+=x*x*prod(nu[j]for j in S)
        for j in range(i,3):
            terms=Counter()
            for S,x in Li.items():
                for L,y in H[j].items():
                    terms[tuple(sorted(S+L))]+=x*y
            for S,v in terms.items():
                key=tuple(2-(m==i)-(m==j)-S.count(m)for m in legs)
                assert min(key)>=0
                A=prod(nu[m]for m in S)*prod(fac(d)for d in Counter(S).values())
                fourth[key]+=(1 if j==i else 2)*v*v*A
    return supported(second),supported(fourth)
@cache
def prices(t):
    nu=[rnd((1-exp(2*v*t)[0])/v)for v in q]
    damp=[exp(v*(h-t))[1]for v in q]
    integ=[rnd((1-exp(v*t)[0])/v)for v in q]
    return damp,nu,integ
def local(A,t):
    damp,nu,integ=prices(t)
    H=[{S:rnd(x*damp[i]*prod(damp[j]for j in S))for S,x in Li.items()}for i,Li in enumerate(A)]
    v2,v4=polys(H,nu)
    def err(p,D):
        delta=[rnd(x*y)for x,y in zip(integ,D)]
        U=fieldL[p]
        M=[root(q0**(p//2)*fac(p//2),p)for q0 in nu]
        value=F()
        for i in legs:
            j,k=(i+1)%3,(i+2)%3
            x=H[i][j,]*delta[j]*U[k]+H[i][k,]*delta[k]*U[j]
            x+=H[i][tuple(sorted((j,k)))]*(M[j]*delta[k]+M[k]*delta[j]+delta[j]*delta[k])
            value+=x*x
        return root(value)
    s2=err(4,D4);s4=err(8,D8)
    return rnd((root(v2)+s2)**2),rnd(DU*(root(v4,4)+s4)),v2,s2,s4
def calc(N):
    dt=h/N
    init=supported({(1,1,1):F(1)})*rnd(abs(previous(0))+F('1e-14'))**2
    M=init;cross=drift=F()
    cost=[]
    for e in range(4):
        K=fixed(e)
        z=Counter()
        for j in range(1,N+1):
            v,d,p,s,t=local(K,dt*j)
            M+=dt*v
            cross+=2*dt*d*root(M)
            drift+=dt*d
            z['martingale']+=dt*v/16
            z['drift_rms']+=dt*d/4
            z['ou']+=dt*p/16
            z['rms2']+=dt*s
            z['rms4']+=dt*t
        cost.append({a:out(x)for a,x in z.items()})
    clean=(M+cross+drift**2)/16
    sensor=F(load('density_tri_variance/sensor')['upper'])
    return dict(cells=N,edges=cost,weights=[out(x)for x in W],init=out(init/16),
                M=out(M/16),cross=out(cross/16),remainder=out(drift**2/16),
                clean=out(clean),sensor=out(sensor),second=out(clean+sensor))
if __name__=='__main__':
    res=calc(128)
    print(json.dumps(res,indent=1))
    path=here/'checked.json'
    if '--store'in sys.argv:
        with path.open('x')as f:json.dump(res,f,indent=1);f.write('\n')
    else:assert res==json.loads(path.read_bytes())
