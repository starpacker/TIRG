"""Independent replay of certificates only. No optimizer or upstream modules imported."""
from fractions import Fraction as F
from math import ceil,comb,factorial,prod
from itertools import product
from pathlib import Path
from functools import lru_cache
import json
import sympy as sp

assert __debug__
here=Path(__file__).resolve().parent
def read(s):return json.loads((here.parent/(s+'.json')).read_bytes())
src=read('stein_perp/checked')
gr=read('stein_perp/weighted')
global_op=read('stein_op/checked')['order']
spectrum=read('stein/signed')['bounds']
grid={x:9*sum(t*t for t in x) for x in product(range(-3,4),repeat=3) if sum(t*t for t in x)<=9}
nz={x:k for x,k in grid.items() if k}
assert len(nz)==122
base={int(k):F(v['0']['upper'])/9 for k,v in read('stein_diss/block').items()}
mass=F('2.974')
R=F('.00141911')
assert F(read('stein/form')['mean_error_upper'])<R

def algebra():
    # Work directly with d,u,Z. No division by d or u.
    d,u,z=sp.symbols('d u z',real=True)
    J=u*((z+d+u)**3-z**3)/6+3*d*d*z*z/20-u**4/50-d**3*u/6
    p=sp.Poly(J,z)
    a,b,c=p.all_coeffs()
    assert sp.expand(a-((2*u+d)**2/8+d*d/40))==0
    r=u+d
    P=65*(r*r+18*r*d/13-7*d*d/5)**2+d**2*(122*r*r/13-2*r*d+23*d*d/5)
    det=sp.expand(4*a*c-b*b)
    assert sp.expand(det-u**2*P/1500)==0
    assert 4*F(122,13)*F(23,5)>4
    return str(sp.factor(det))

def ceilgrid(x,n):return F(ceil(x*10**n),10**n)
@lru_cache(None)
def upper(x,n=2):
    assert x>=0 and n>0
    k=10**42
    y=ceil(x*k**n)
    if not y:return F()
    l,r=0,1<<((y.bit_length()+n-1)//n)
    while l+1<r:
        m=(l+r)//2
        if m**n<y:l=m
        else:r=m
    assert (r-1)**n<y<=r**n
    return F(r,k)
@lru_cache(None)
def logupper(x):
    # Taylor at one after 16 upper square roots, with odd truncation.
    assert x>0
    for _ in range(16):x=upper(x)
    h=x-1
    assert abs(h)<F('0.01')
    return ceilgrid(2**16*sum((-1)**(j+1)*h**j/j for j in range(1,14)),32)
@lru_cache(None)
def mgf(h):
    assert 0<2*h<mass
    return h*F('.824')**2/(1-2*h/mass)+sum(logupper((mass+k)/(mass+k-2*h)) for k in grid.values())/2

@lru_cache(None)
def tail(p,H):
    v=F(81)/(81+mass)
    u=H*H/(2*v)
    # Integral of r^p(r+u)^60 exp(-r-u) / 60! on the positive axis.
    nom=sum(F(comb(60,a)*factorial(a+p),factorial(60))*u**(60-a) for a in range(61))
    den=F(1)
    for j in range(520,0,-1):den=1+den*u/j
    return (v/H)**2*upper(nom/den,p//2)

@lru_cache(None)
def convolution(k):
    assert 0<=k<9
    S={x:F() for x in nz}
    for a,i in nz.items():
        for b,j in nz.items():
            l=tuple(x+y for x,y in zip(a,b))
            if l not in nz:continue
            neg=tuple(x-y for x,y in zip(a,b))
            S[l]+=F(nz[l],1)/((i-k)*(j-k)*(1 if neg in nz else 2))
    return upper(max(S.values()))

def cost(p):
    s=spectrum[str(p)]
    return F(s['HS'])**2+(p-2)*min(F(s['op']),F(global_op[str(p)]['op']))**2
def more(p,row):
    H,b,e=map(F,[row['H'],row['beta'],row['eta']])
    assert H>0 and 0<b<1 and 0<e<1
    assert convolution(F())<=F('1.529')
    lam=1-H/50*F('1.529')-F('.0486')/(1-b)+(1-e)/81-(H/50)**2/(1-e)
    C=cost(p)+F('.1944')*tail(p,H)/b
    assert lam>0
    t=((p-1)*R+upper((p-1)**2*R**2+4*p*(p-2)*C*e))/(2*p*e)
    assert t**(p-2)*(2*C+R*t)/(9*p*lam)<=F(row['R'])
    return F(row['R'])
def factors(p,row,key):
    radial=key=='radial'
    H,b,k,*rem=map(F,row[key])
    assert H>0 and 0<b<1
    alpha=F(1,24) if radial else F('.02')
    h=H/50
    t=convolution(k)
    a=1+h*t*k
    c=1-h*t-F('.09')**2/(4*alpha*(1-b))
    C=cost(p)+F('.18')**2*tail(p,H)/(4*alpha*b)
    assert c>0
    if radial:
        n=rem[0]
        assert 0<n and c>=h*h/n
        return 1-n,n+a-1+9*(c-h*h/n),C
    return a,c,C
def entropy(p,j,row,t,v):
    q=row['q']
    assert q>p and t>0 and v>=0
    h=F(row['h'])
    a=(j-1)*q-p
    theta=F(a,a+q)
    cap=base[q]*upper(theta**a*(1-theta)**q,p)
    # tangent at t transferred to v using the positive part of the slope
    derivative=mgf(h)+(p*logupper(cap)+q*logupper(1/t)-q)/(q-p)
    return (max(0,derivative)*v+F(q,q-p)*t)/h
def test(p,j,y,x,row,gradient):
    a,b,C=factors(p,row,'radial')
    A,c,D=factors(p,row,'nonzero')
    assert 0<x<y
    lam=F(2*j,p)
    z=x*F(row['ratio']) if gradient else x
    assert 0<z<=x
    def check(v):
        def root(m):return (1+F(m,p)*(v/z-1))*upper(z**m,p)
        fs=C*root(p-2)+R*root(p-1)-a*v-b*(2*v-z)*z/y
        fw=D*upper(y**(p-2*j),p)*root(2*j-2)-A*v+F('.15')*entropy(p,j,row,y-z,y-v)
        return ((1-lam)*fs+lam*fw)/(lam*c)
    if gradient:
        bound=F(row['bound'])
        slack=bound-max(check(0),check(x))
    else:
        bound=9*x
        slack=bound-check(x)
    assert slack>0,(p,j,gradient,float(slack))
    return slack/bound

def run():
    det=algebra()
    for q,t in src['extended'].items():base[int(q)]=more(int(q),t)
    margins=[[],[]]
    result={}
    for p in range(4,15,2):
        d=src['bounds'][str(p)]
        assert F(d['old'])**p>=base[p]
        y=yg=base[p]
        for j in range(2,p//2+1):
            r=d['steps'][str(j)]
            x=F(r['ratio'])*y
            margins[0].append(test(p,j,y,x,r,False))
            X=F(r['value'])
            assert X>=x
            margins[1].append(test(p,j,yg,X,gr[str(p)][str(j-1)],True))
            y=ceilgrid(x,21)
            yg=X
        assert F(d['new'])**p>=y
        result[p]=[d['new'],gr[str(p)][str(p//2-1)]['bound']]
    return dict(det=det,steps=[len(t) for t in margins],
        relative_slack_floor_1e21=[min(t)*10**21//1 for t in margins],
        extension=sorted(p for p in base if p>14),bounds=result)
if __name__=='__main__':print(json.dumps(run(),indent=2))
