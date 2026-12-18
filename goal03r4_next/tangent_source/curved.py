"""Layer-cake integration of all nonnegative Taylor coefficients, not just the chord."""
from current import *
import price as baseprice
T=10
def integer(t):
    return int(up(t)*S)
@lru_cache(None)
def layers():
    thresholds=[]
    u=F(0)
    for w,p in grid():
        v=u+w/B
        widths=[integer(v**i-u**i) for i in range(1,T+1)]
        chance={(n,k):integer(rt(p**(k-n),k)) for n in LEVELS for k in LEVELS if k>n}
        thresholds.append((widths,chance))
        u=v
    assert u==1
    return thresholds
@lru_cache(None)
def series(n):
    N=n//2+1
    H=[[comb(2*i,2) if j==i-1 else 2*i*(n-2*i) if j==i else
        comb(n-2*i,2) if j==i+1 else 0 for j in range(N)] for i in range(N)]
    m=comb(n,2)
    assert all(sum(row)==m for row in H)
    data=[]
    v=H
    for i in range(1,T+1):
        data.append([[integer(b*B**i/factorial(i)) for b in row] for row in v])
        v=[[sum(x*y for x,y in zip(row,col)) for col in zip(*H)] for row in v]
    tail=up((B*m)**(T+1)/factorial(T+1)/(1-B*m/(T+2)))
    return data,tail
def ramp(z,n,j):
    J=integer(z[n][j])*S
    if n==max(LEVELS):return [J]*T
    opts=[]
    for k in LEVELS:
        if k<=n:continue
        a,h=divmod(j*k,n)
        value=z[k][a]**(n-h)
        if h:value*=z[k][a+1]**h
        opts.append(((n,k),integer(rt(value,k))))
    sums=[0]*T
    for width,chance in layers():
        h=min(J,min(common*chance[key] for key,common in opts))
        for i,w in enumerate(width):sums[i]+=h*w
    a=[min(J,(u+S-1)//S) for u in sums]
    if 2*n in z:
        g=cov(F('.111555234')/32,F('.000982446'),z[n][j],z[2*n][2*j])
        a[0]=min(a[0],integer(g/B)*S)
    return a
def interpolate(z):
    # All log-convexity steps are at the same time and for the same two weights.
    for n in (8,6,4,2):
        for j in range(len(z[n])):
            low=([F(1)] if n==2 else z[n-2])
            opts=[z[n][j]]
            for r,v in enumerate(low):
                if 0<=2*j-r<len(z[n+2]):opts.append(rt(v*z[n+2][2*j-r]))
            if 0<j<n//2:opts.append(rt(z[n][j-1]*z[n][j+1]))
            z[n][j]=min(opts)
    return z
def step(z,rule=ramp):
    out={}
    for n in LEVELS:
        mat,tail=series(n)
        q=[rule(z,n,j) for j in range(len(z[n]))]
        nextrow=[]
        for i,x in enumerate(z[n]):
            total=sum(sum(w*q[j][k] for j,w in enumerate(m[i])) for k,m in enumerate(mat))
            nextrow.append(up(x+F(total,S**3)+tail*max(z[n])))
        out[n]=nextrow
    return interpolate(out)
def data():
    from radial import sharpen
    xs=certify()
    z=interpolate({2:xs[:2],4:xs[2:5],**sharpen(xs[5:9])})
    return z,xs[-2],xs[-1]
def verify(rule=ramp):
    z,q,s=data()
    for n in LEVELS:print('initial',n,*map(float,z[n]))
    fee=[];h4=q4price(False)
    for i in range(16):
        a,o=source(z,q,s,h4)
        print(i,'e2,o2,e4,e2o2,o4, even,odd',*map(float,z[2]+z[4]+[a,o]))
        fee.append((a,o))
        z=step(z,rule)
    t=sum(sum(x) for x in fee)
    print('charges',*map(float,[*map(sum,zip(*fee)),t,t/16,rt(t)]))
    print('exact total',t)
    return t
if __name__=='__main__':
    assert __debug__
    verify()
