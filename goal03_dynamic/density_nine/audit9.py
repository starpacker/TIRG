"""Checks independent of the Laurent antiderivatives and of the Wick replacement."""
from kernel9 import *
from charge import c,slots,components,defect,total,read
import mpmath as mp
from itertools import combinations
P=mp.mpf
mp.mp.dps=43

def mpf(x):return P(x.numerator)/x.denominator

@cache
def exp(u):return mp.exp(u/D)

@cache
def quad(a,b):
    x,w=mp.gauss_quadrature(11,'legendre')
    return [(a+(b-a)*(r+1)/2,v*(b-a)/2)for r,v in zip(x,w)]

def val(row,x):return mp.fsum(mpf(y)*exp(P(t)+b*x)*x**l for (t,b,l),y in row.items() if y)

def original(word,x):
    L=[max(0,r-x) for r in word]
    n=sum(r>0 for r in L)
    A=[sum(-mp.expm1(-r*s*m/D) for r in L)*D/(s*m) for s in (1,2,3)]
    square=sum(mp.expm1(-2*r*m/D)**2 for r in L)*(P(D)/(2*m))**2
    B=A[1]**2/8+square/12
    V=A[0]*A[1]/2+P(D)*(A[0]-A[2])/(12*m)+P(D)*(A[1]-A[2])/(2*m)
    return -P('.824')/250*exp(-sum(q*r for q,r in zip(k.rates,L)))*((n+2)*B+(n+1)*V/2)

@cache
def raw_words():
    groups=defaultdict(list)
    for word,w in k.weights().items():
        for j in range(max(word)):
            groups[j,tuple(u if u<=j else -1 for u in word)].append((word,mpf(w)))
    return groups

@cache
def full_kernel(j,T,x):
    return mp.fsum(w*original(word,x) for word,w in raw_words()[j,T])

def reverse():
    C,S,H,rows,_=build9()
    x0=P(0);x1=P(1)
    center=mp.fsum(
        w*full_kernel(j,T,j+u)*exp(-sum(q*(j+u-z) for q,z in zip(k.rates,T) if z>=0))
        for (j,T)in raw_words()for u,w in quad(x0,x1))
    err=abs(center-mp.fsum(mpf(v)*exp(P(t))for t,v in C.items()))
    count=1
    for x in map(P,['.0625','.25','.5625','.875']):
        parts=defaultdict(lambda:P(0))
        for j,T in raw_words():
            for l in range(j+1):
                if not any(0<=v<=l for v in T):continue
                mid=any(v>l for v in T)
                def fac(y):
                    return exp(-sum(q*max(0,y-z) for q,z in zip(k.rates,T) if z>=0))
                for p in ([j-l] if mid or j==l else [j-l-1,j-l]):
                    if mid:
                        charge=full_kernel(j,T,j+x)*mp.fsum(w*fac(l+u)for u,w in quad(x0,x1))/250
                    else:
                        start=max(x0,p+x+l-j)
                        stop=min(x1,p+x+l+1-j)
                        assert stop>start
                        charge=mp.fsum(w*full_kernel(j,T,j+u)*fac(j+u-p-x) for u,w in quad(start,stop))/250
                    for index,r in enumerate(T):
                        if 0<=r<=l:
                            rem=tuple(sorted((min(i,2),-1 if z<0 else max(0,z-l)) for i,z in enumerate(T)if i!=index))
                            parts[min(index,2),rem,p]+=charge
        assert set(rows)==set(parts)
        for tag,row in rows.items():
            err=max(err,abs(val(row,x)-parts[tag]))
            count+=1
    assert err<P('1e-25'),err
    return count,mp.nstr(err,6)

def forward():
    C,S,H,rows,_=build9()
    err=P(0)
    count=0
    for x in map(P,['0','.125','.375','.625','.875']):
        parts=defaultdict(lambda:P(0))
        for (i,rem,j),row in rows.items():
            R=k.rates[i]+sum(k.rates[z]for z,l in rem if l==0)
            mid=[(l,k.rates[z]) for z,l in rem if l>0]
            start=min((l for l,q in mid),default=0)
            for r in range(j+1):
                obs=tuple(sorted((z,-1 if l>r else l)for z,l in rem))
                rx=[(j+u,w*val(row,u))for u,w in quad(x if j==r else P(0),P(1))]
                if r<start:
                    # In the lag coordinate y is integrated up to the first
                    # surviving integer frame or the end of its own cell.
                    ry=[(r+x+u,w*R/D*exp(-R*u)/(1-exp(-P(R))))for u,w in quad(P(0),min(P(1),start-r-x))]
                else:ry=[(r+x,1)]
                for n in (1,3,5):
                    nu=n*m+sum(k.rates[a]for a,l in rem if l<0)
                    vx=mp.fsum(v*exp(-nu*(u-r-x)) for u,v in rx)
                    vy=mp.fsum(v*exp(nu*(u-r-x)-sum(q*max(0,l-u)for l,q in mid)) for u,v in ry)
                    parts[(i,obs,r),n]+=vx*vy/250
        check=Counter()
        for tag,channels in H.items():
            for n,row in channels.items():
                err=max(err,abs(val(row,x)-parts[tag,n]))
                count+=1
                if x==0 and tag[2]==0:check[tag[0],n]+=parts[tag,n]*250
        if x==0:
            for key,v in S.items():
                err=max(err,abs(check[key]-mp.fsum(mpf(y)*exp(P(u)) for u,y in v.items())))
                count+=1
    assert err<P('1e-25'),err
    return count,mp.nstr(err,6)

def polynomial():
    # An algebraic test vector with forced reality. No sample or time evolution.
    X=[complex((v*7)%13-6,(v*3)%17-8)/47 for v in range(61)]
    X=X+[.935]+[z.conjugate()for z in X[::-1]]
    Y=X.copy();Y[61]-=.824
    @cache
    def wick(u):
        if not u:return 1
        a=u[0];b=u[1:];r=122-a
        y=Y[a]*wick(b)
        if r in b:y-=b.count(r)*500/c.q[a]*wick(b.replace(bytes([r]),b'',1))
        return y
    drift={}
    for a in (*slots[:3],61):
        src=1.974*X[a]-(2.974*.824 if a==61 else 0)
        for i,vi in enumerate(c.X):
            for j,vj in enumerate(c.X):
                w=tuple(x-y-z for x,y,z in zip(c.X[a],vi,vj))
                if w in c.id0:src-=X[i]*X[j]*X[c.id0[w]]/6
                if w==(0,0,0):src-=.18*sum(x*y for x,y in zip(vi,vj))*X[i]*X[j]
        drift[a]=src
    assert abs(sum(float(WICK[n])*wick(bytes([61])*n) for n in (1,3,5))-Y[61]**5)<1e-13
    count=0
    err=0.
    for n in (1,3,5):
        word,q,A,P0=components(n)
        for i,y in zip((*slots[:3],61),A):
            direct=drift[i]*wick(word.replace(bytes([i]),b'',1))
            err=max(err,abs(direct-sum(v/c.B*wick(w) for w,v in y.items())))
            count+=1
        for l in range(1,5):
            for indices in combinations(range(4),l):
                word=bytes(sorted([slots[i] for i in indices]+[61]*n))
                direct=sum(drift[a]*wick(word[:j]+word[j+1:]) for j,a in enumerate(word))
                err=max(err,abs(direct-sum(v/c.B*wick(w)for w,v in defect(word).items())))
                count+=1
    assert err<1e-12
    return count,err

def audit():
    vals=read('density_nine/dynamic')
    ref=read('density_nine/prices')
    for key,units in vals['units'].items():
        for j,row in enumerate(units):
            for i,y in enumerate(row):
                assert abs(F(y)-sum(F(rec[key][j][0])for (q,e,t0),rec in vals['pieces']if q==k.rates[i]))<F('1e-17')
    assert json.loads(json.dumps(total(vals)))==ref
    return dict(reverse=reverse(),forward=forward(),polynomial=polynomial())

if __name__=='__main__':
    z=audit()
    if '--write' in sys.argv:record('audit',z)
    print(json.dumps(z,indent=1))
