"""Deterministic Fourier-shift traces of the quadratic Gaussian vector OU. Both orientations included."""
from fractions import Fraction as F
from math import factorial,comb,ceil,isqrt
from itertools import product
from pathlib import Path
from functools import lru_cache
import sys,json
here=Path(__file__).resolve().parent
def load(n):
    return json.loads((here.parent/n).with_suffix('.json').read_bytes())
def text(x,up=True):
    v=10**27
    n=ceil(v*x) if up else v*x//1
    return ('-' if n<0 else '')+f'{abs(n)//v}.{abs(n)%v:027d}'
def upper_root(x,n=2):
    assert x>=0
    a,b=0,10**31
    v=x*b**n
    while b**n<v:b*=2
    while b-a>1:
        m=(a+b)//2
        if m**n>=v:b=m
        else:a=m
    return F(b,10**31)
def shell(a):return 9*sum(x*x for x in a)
def shift(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a):return tuple(-x for x in a)
S=[k for k in product(range(-3,4),repeat=3) if shell(k)<=81]
ix={k:i for i,k in enumerate(S)}
assert len(S)==123
def q(k):return shell(k)+F('2.974')
def step(j,k):
    # from j to j+k, or 0 outside the physical sphere
    u=shift(j,k)
    if u not in ix:return F()
    return ((shell(j)-shell(k))*q(j)+(shell(u)-shell(k))*q(u))/(25*(q(j)+q(u)+q(k))*q(j))
places=74
B=10**places
ZERO=(0,)*6
def triples(n):
    for i in range(n+1):
        for j in range(n-i+1):yield i,j,n-i-j
def trace(cam,N):
    K=tuple(map(tuple,load('sensor_row/price')[cam]['visible']))
    assert tuple(map(minus,K[:3]))==K[3:]
    W=[[step(j,k)for j in S]for k in K]
    m=sum(sum(step(shift(j,k),minus(k))*step(j,k) for j in S if shift(j,k)in ix) for k in K)/2
    assert max(abs(x) for row in W for x in row)<=1
    H=[[round(x*B)for x in row]for row in W]
    @lru_cache(None)
    def ind(L):
        return [(i,ix[u]) for i,j in enumerate(S) if (u:=shift(j,L)) in ix]
    layer={ZERO:((0,0,0),[B]*len(S))}
    logpart={}
    # absolute entrywise error on scale B, per multiindex
    # |P_n| <=6^n. Replace a row coefficient, propagate old error, and round once.
    d=0
    maxd=0
    nrows=0
    for n in range(1,N+1):
        nxt={}
        for a,(L,X) in layer.items():
            I=ind(L)
            for k,g in enumerate(K):
                L1=shift(L,g)
                if shell(L1)>324 or (9*(N-n))**2<shell(L1):continue
                b=a[:k]+(a[k]+1,)+a[k+1:]
                if b not in nxt:nxt[b]=(L1,[0]*len(S))
                y=nxt[b][1];r=H[k]
                for i,j in I:
                    if X[i] and r[j]:y[i]+=X[i]*r[j]
        d=6*d+6**n+1
        for b,(L,Y) in nxt.items():
            for j,v in enumerate(Y):
                if v:Y[j]=v//B
            if L==(0,0,0):
                lo=sum(Y)
                logpart[b]=[F(lo+s*123*d,2*n*B)for s in [-1,1]]
                maxd=max(maxd,d)
        nrows+=len(nxt)
        layer=nxt
    assert maxd*123<F(B,10**55)
    return logpart,m,dict(nonzero_candidates=len(logpart),states=nrows,round_error_per_trace='1e-55')
def coeffs(L):
    @lru_cache(None)
    def series(a):
        if a==ZERO:return F(1),F(1)
        total=[F(),F()]
        for b,(l,u) in L.items():
            h=tuple(k-j for k,j in zip(a,b))
            if min(h)<0:continue
            r,s=series(h)
            prod=(l*r,l*s,u*r,u*s)
            total[0]+=sum(b)*min(prod)
            total[1]+=sum(b)*max(prod)
        return tuple(x/sum(a)for x in total)
    def evaln(n):
        v=[F(),F()]
        for a in triples(n):
            c=2**n*factorial(n)*factorial(a[0])*factorial(a[1])*factorial(a[2])
            w=series(a+a)
            for j in (0,1):v[j]+=c*w[j]
        return v
    return evaln
def report(cam,N=8):
    L,m,t=trace(cam,2*N)
    evaluator=coeffs(L)
    vals=[evaluator(n)for n in range(N+1)]
    assert vals[1][0]<=m<=vals[1][1]
    s=F(load('density_mark_center/mass_checked')['sigma'])
    assert all(0<=x<=y and y-x<F(1,10**34)for x,y in vals)
    def central(n):
        v=[F(),F()]
        for j in range(n+1):
            f=comb(n,j)*(-m)**(n-j)
            for k in (0,1):v[k]+=f*vals[j][(k+int(f<0))%2]
        return v
    tax={}
    for n in range(1,N//2+1):
        lo,hi=vals[n];a,b=central(n)
        raw=hi+s*upper_root(vals[2*n][1]-lo**2)
        plus=upper_root(central(n-1)[1]*central(n+1)[1]) if n%2 else b
        plus+=s*upper_root(central(2*n)[1]-max(a,0)**2) if n%2==0 else s*upper_root(central(2*n)[1])
        if n%2:plus=min(plus,(plus+b+s*upper_root(central(2*n)[1]-max(a,0)**2))/2)
        tax[str(n)]=dict(raw=text(raw),norm=text(upper_root(raw,2*n)),positive=text(plus))
    return dict(camera=cam,exact_mean=str(m),gaussian=[[text(a,False),text(b)]for a,b in vals],
                central=[[text(a,False),text(b)]for a,b in map(central,range(0,N+1))],
                mu_upper=tax,**t)
if __name__=='__main__':
    out={k:report(k)for k in 'AB'}
    print(json.dumps(out,indent=1))
    f=here/'moments.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(out,fp,indent=1);fp.write('\n')
    elif f.is_file():assert json.loads(f.read_bytes())==out
