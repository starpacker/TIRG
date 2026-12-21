"""Stationary marked Jacobian column norms. Preserve output and input orbits."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from collections import Counter,defaultdict
from itertools import product
from math import comb,prod,ceil,factorial
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'burn_stein'))
import burn_prices as bp
mm=bp.install()
sm=bp.st.sm
up,out=bp.up,bp.out
assert __debug__
rt=lambda x:up(x,F(1,2))
delta=F('.115')
z=F('.824')
b=F('1.974')
h=b-z*z/2
K=lambda x:9*sum(i*i for i in x)
add=lambda i,j:tuple(a+b for a,b in zip(i,j))
N=[i for i in product(range(-3,4),repeat=3) if 0<K(i)<=81]
q={i:K(i)+F('2.974') for i in N}
pairs=defaultdict(list)
for i,j in product(N,N):
    k=add(i,j)
    if K(k)>0:pairs[k].append((i,j))
assert len(N)==122

def herr(c,n=14):
    z={0:F(1)}
    val=[F(1)]
    for _ in range(n):
        y=Counter()
        for k,x in z.items():
            for j,p in c.items():
                for l in range(min(k,j)+1):
                    y[k+j-2*l]+=x*p*comb(k,l)*comb(j,l)*factorial(l)
        z=y
        val.append(y[0])
    return tuple(val)

def projected(a):
    # ||sqrt(a) (G^2)||; ||sqrt(a) G*||; ||sqrt(a) (W^2)||/w^2.
    s=f=F()
    t=Counter()
    row=Counter()
    col=Counter()
    for k,v in a.items():
        r=F()
        for i,j in pairs[k]:
            c=v/(q[i]*q[j])
            t[i]+=4*c
            r+=c
            row[k]+=v/q[j]
            col[i]+=v/q[j]
        s+=2*r
        f+=r*r
    pure=herr({0:s,2:rt(sum(x*x for x in t.values())),4:rt(f)})
    vals=list(row.values())+list(col.values())
    v=max(vals)
    tr=sum(t*t for t in vals)/2
    mixed=tuple([F(),sum(row.values())]+[
        prod(range(1,2*l,2))*tr*v**(l-2) for l in range(2,19)])
    det=rt(min(sum(a.values()),max(v*len(pairs[k]) for k,v in a.items())))
    return pure,mixed,det

def around(v):
    j=int(v)
    return ((j,F(1)),) if j==v else ((j,j+1-v),(j+1,v-j))

@cache
def moment(seq,m,x):
    if not m:return F(1)
    if not x:return None
    u=F(m,2)/x
    if u>len(seq)-1:return None
    opts=[prod(up(seq[i],x*w) for i,w in around(u))]
    if seq[0]==0:
        opts=[]
        for i in range(ceil(u),len(seq)):opts.append(up(seq[i],F(m,2*i)))
    return min(opts)

@cache
def pay(seq,g,v,t,x):
    if not t:return sm.norm(1,v,x) if v else F(1)
    if not v:return moment(seq,t,x)
    opts=[]
    for r in (F(1,2),F(1,3),F(2,3),F(1,4),F(3,4)):
        a=moment(seq,t,x*r)
        w=sm.norm(1,v,x*(1-r))
        if a is not None and w is not None:opts.append(a*w)
    return min(opts,default=None)

@cache
def mon(seq,g,v,a,b,t):
    n=a+b
    opts=[]
    for r in range(2,15,2):
        if n>r or n==r and (g+v+t):continue
        x=1-F(n,r)
        cost=pay(seq,0,v,t,x)
        if cost is None:continue
        opts.append(mm.angle(a,b,(0,0,0),r)*mm.c.zero(g,x)*cost)
        if n==0:break
    assert opts,(g,v,a,b,t)
    return min(opts)

@cache
def raw(seq,g,v,b,t):
    return sum(comb(g,i)*comb(v,j)*mon(seq,g-i,v-j,i,b+j,t)
               for i in range(g+1) for j in range(v+1))

@cache
def pure(y,v):
    return bp.st.absolute(y,2*v)

@cache
def gauss2(w):
    # Envelope for sum w_k |X_k|².
    a=tuple(v/q[i] for i,v in zip(N,w))
    c=[F(1)]
    powers=[sum(x**r for x in a) for r in range(1,15)]
    for n in range(1,15):
        v=sum(comb(n-1,j-1)*2**(j-1)*factorial(j-1)*powers[j-1]*c[n-j] for j in range(1,n+1))
        c.append(F(ceil(v*10**22),10**22))
    return tuple(c)

def field(n,v,w):
    w=tuple(max(F(),a) for a in w)
    d=max(w)
    if not d:return F()
    g=gauss2(w)
    return min(d*pure(n,v+1),raw(g,n,2*v,0,2)+2*rt(d)*raw(g,n,2*v,1,1)+d*raw((),n,2*v,2,0))

def square(n,v,prices):
    a,b,c=prices
    return (rt(raw(a,n,2*v,0,2))+2*rt(raw(b,n,2*v,2,2))+c*rt(raw((),n,2*v,4,0)))**2

def column(k):
    I=[i for i in N if K(i)==k]
    ps={}
    for r in pairs:
        val=[z+F(36,100)*sum(x*y for x,y in zip(i,r)) for i in I if K(add(i,r))<=81]
        if val:ps[r]=(F(len(val),len(I)),sum(val)/len(I),sum(x*x for x in val)/len(I))
    full=projected({r:c[0] for r,c in ps.items()})
    sub=projected({r:c[0] for r,c in ps.items() if r in q})
    assert set(N)<=set(ps)
    a=[ps[i][0] for i in N]
    y=[ps[i][1] for i in N]
    c=[ps[i][2] for i in N]
    results=[]
    for j in range(5):
        options=[]
        for d in [F(),F(3,2)]:
            parts=Counter()
            for l in range(j+1):
                p=2*(j-l)
                w=comb(j,l)*delta**l
                u=d if not l else F()
                diag=[h*h+(p+1)*u,-2*h*z-u*(z+z**3/6),z*z-h-u*(1+z*z/2),z*(1-u/2),F(1,4)-u/6]
                assert diag[1]<0 and diag[2]<0
                m=[2*t+z+u*(K(i)/F(50)-z/2) for t,i in zip(y,N)]
                assert min(m)>=0
                div=-4*diag[2]
                parts['diag']+=w*((diag[0]+diag[1]**2/div)*pure(p,l)+
                       abs(diag[3])*pure(p+3,l)+max(F(),diag[4])*pure(p+4,l)+pure(p,l+2)/4)
                m0=field(p,l,[t-h for t in c])
                m1=min(field(p+1,l,m),field(p,l+1,[t*t/div for t in m]))
                m2=field(p+2,l,[t+(1-u)/2 for t in a])
                parts['field']+=w*(m0+m1+m2)
                parts['square']+=w*square(p,l,full)/4
                t=[s-u/6 for s in a]
                n0=field(p,l,[r*r/s for r,s in zip(y,a)])
                n1=field(p+1,l,[2*abs(r*v)/s for r,v,s in zip(y,t,a)])
                n2=field(p+2,l,[v*v/s for v,s in zip(t,a)])
                parts['cross']+=w*rt((n0+n1+n2)*square(p,l,sub))
            options.append(dict(d=str(d),parts={k:out(x) for k,x in parts.items()},upper=out(sum(parts.values()))))
            print(k,j,d,float(options[-1]['upper']),file=sys.stderr,flush=True)
        results.append(dict(upper=out(min(F(v['upper']) for v in options)),options=options))
    return results

def run():
    prices={k:column(k) for k in (9,18,45)}
    return dict(upper={k:[x['upper'] for x in v] for k,v in prices.items()},detail=prices)
if __name__=='__main__':print(json.dumps(run(),indent=1))
