"""Rational upper estimates for the marked histories."""
from remerge import *
from speed import root,cumulant
from static import emit,norms
from math import ceil
import json
N=k.N
eta=F('.68261479')
b=F('40.497')
u=10**45
G=10**24
assert __debug__
def up(x):return F(ceil(x*G),G)
def out(x):
    n=ceil(x*G)
    s=str(abs(n)).zfill(25)
    return ('-' if n<0 else '')+s[:-24]+'.'+s[-24:]
@cache
def exp(x):
    assert 0<=x<=1
    v=F(1)
    for j in range(30,0,-1):v=1+v*x/j
    return up(v+F(3,fac(31)))
def bern(rows):
    # One joint signed vector for each Bernstein index. Protect uniform truncation.
    val=[]
    e=F()
    for n in dn:
        a,q=k.powers(rows[n])
        e=max(q,e)
        val.append([sum(x*y for x,y in zip(a,r))for r in k.C])
    assert e<F('1e-18')
    return list(zip(*val)),ceil(e*k.S*k.M)
def tab(A,grp,rows):
    B,e=bern(rows)
    est={}
    for d,a in gram(A,grp).items():
        a0=[]
        den=(k.S*k.M)**2
        for v in B:
            y=sum(w*(x*z) + abs(w)*e*(abs(x)+abs(z)+e) for w,(x,z)in zip(a,((x,z)for x in v for z in v)))
            assert y>=0
            a0.append(ceil(y*u/den))
        est[d]=a0
    return est
@cache
def field(w,r):
    return root(prod(F(fac(n*r//2))*F(500,c.q[j])**(n*r//2)for j,n in Counter(w).items()),r)
@cache
def lower(m):
    assert any(m)
    return 9*sum(map(abs,m))+ms*max(map(abs,m))
def growth(w,a):
    assert 0<a<=F(1,2)
    return max(F(),2*b*a-(4*(1-a)*a-2*eta*a)*lower(c.mom(w)))
def shifts(A,rem,j,a,r):
    E=defaultdict(list)
    for i,l in rem:
        if l>=0:E[l].append(slots[i])
    s=F()
    end=j+1
    p=a-F(3-len(A),r)
    w=A
    for l in sorted(E,reverse=True):
        s+=growth(w,p)*(end-l)
        end=l
        p+=F(len(E[l]),r)
        w+=bytes(E[l])
    s+=growth(w,p)*end
    assert p==a
    return up(exp(s*h)*prod(field(bytes(v),r)for v in E.values()))
def cost(X,p):
    a=p-1
    deg=max(X)
    powers={d:a.numerator**d*a.denominator**(deg-d)for d in X}
    den=u*a.denominator**deg
    V=[0]*(N+1)
    for d,y in X.items():
        t0=powers[d]
        for i,v in enumerate(y):V[i]+=v*t0
    return up(sum(root(F(z,den),prec=10**30)for z in V)/(N+1))
def choose(X,A,rem,j,options):
    # The minimizer is only proposed in floats. Re-evaluate the chosen rational point.
    import numpy as np
    n=3-len(A)
    rs=range(18,85,2)if n else [20]
    marks=[d for d,v in options]
    t0=np.array([float(a)for a,v in options])[:,None]
    t1=np.array([float(v)for a,v in options])[:,None]
    V=np.stack([X.get(d,[0.]*(N+1))for d in range(max(X)+1)]).astype(float)
    w=np.array([float(prod(field(ww,r) for ww in block(rem))) for r in rs])
    p0=1/(t0-n/np.array(list(rs)))
    est=np.sqrt((p0[:,:,None]-1)**np.arange(V.shape[0])@V).mean(axis=2)*w*t1*np.exp(2*float(b*h)*(j+1)*t0)
    idx,u0=divmod(int(est.argmin()),len(rs))
    a,v=options[idx]
    r=rs[u0]
    p=1/(a-F(n,r))
    return up(v*shifts(A,rem,j,a,r)*cost(X,p)),(str(a),r)
@cache
def block(rem):
    return tuple(bytes(slots[i]for i,l in rem if l==z)for z in set(l for i,l in rem if l>=0))
def evaluate():
    C,S,H=build()
    U={i:cumulant(i)for i in range(3)}
    units=[Counter()for i in range(3)]
    rec=[]
    for (i,rem,j),rows in sorted(H.items()):
        A,E,grp=view(i,rem)
        assert 1<=len(A)<=3
        options=[[(F(1,2),F(1))],[(F(1,4),F(1))],[(F(1,2)-F(1,r),v)for r,v in U[i].items()if r>=6]]
        X=tab(A,grp,rows)
        prices=[choose(X,A,rem,j,op) for op in options]
        for a,(v,rr)in enumerate(prices):units[a][i]+=v
        rec.append([i,rem,j,[[out(v),rr] for v,rr in prices]])
    z,x,y=norms(*emit(t.enclose(C),{k:t.enclose(r)for k,r in S.items()}))
    m=root(sum(z.values()))
    D=[6,24,12]
    M=[root(sum(co[i]**2/D[i]for i in range(3)))if a<2 else sum(co.values()) for a,co in enumerate(units)]
    return dict(C=[out(x-F(1,G)),out(y)],m=out(m),units=[list(map(out,(co[i]for i in range(3))))for co in units],
                mark=[out(y)for y in M],U=[{str(n):out(y)for n,y in u0.items()}for u0 in U.values()],rows=rec)
def price(r):
    g,t0,y=map(F,r['mark'])
    d=json.loads((here.parent/'density_resolve/split.json').read_bytes())['upper']
    Z,sig,en=(F(d[z])for z in ('Z','sigma','E'))
    tau=F(json.loads((here.parent/'local_residual/paired.json').read_bytes())['norm_upper'])
    x={'static':up(sig*F(r['m'])),'nabla':up(root(en)*g),'T':up(root(Z,4)*t0*tau),'U':up(root(Z)*y)}
    a=sum(x.values())
    return dict(Z=str(Z),sigma=str(sig),energy=str(en),tau=str(tau),costs={k:out(v)for k,v in x.items()},
                lower=out(F(r['C'][0])-a),upper=out(F(r['C'][1])+a))
if __name__=='__main__':
    x=evaluate()
    x['result']=price(x)
    assert json.loads(json.dumps(x))==json.loads((here/'checked.json').read_bytes())
    print(json.dumps(x['result'],indent=1))
